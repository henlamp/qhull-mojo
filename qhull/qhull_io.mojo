# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Point input, output formats and Voronoi diagrams (io_r.c).

Scratch buffers use inline arrays and typed pointers across call boundaries.
"""
from cstdio import cptr, cformat, VERSION
from qhull_errors import QhullFailure
from std.collections import Array
from std.ffi import external_call
from std.math import sqrt
from std.memory import Pointer
from raw import load, store
from qhull import cstr, errexit, f64, fprintf, i32, ptr, set_f64, set_i32, set_ptr, set_u32, u32, \
    flag, set_flag, bits, out_ptr, out_at, out_addr, RealOut, IntOut, BoolOut, SetOut, qh_free, qh_malloc
from qhull_layout import *
from qhull_global import PRINTnone, PRINTarea, PRINTaverage, PRINTcoplanars, PRINTcentrums, PRINTfacets, \
    PRINTfacets_xridge, PRINTgeom, PRINTids, PRINTinner, PRINTneighbors, PRINTnormals, PRINTouter, PRINTmaple, \
    PRINTincidences, PRINTmathematica, PRINTmerges, PRINToff, PRINToptions, PRINTpointintersect, \
    PRINTpointnearest, PRINTpoints, PRINTqhull, PRINTsize, PRINTsummary, PRINTtriangles, PRINTvertices, \
    PRINTvneighbors, PRINTextremes, ch, isdigit, isspace, print_at, strtod_s, strtod_t, strtol_s
from qhull_geom import coord, fabs_, facet_id, ferr, first_, fmax_, getangle, getcenter, getcentrum, \
    nearvertex, normalize2, pointid, projectpoint, row, set_coord, sethyperplane_gauss, \
    vertexneighbors, distplane_value
from qhull_geom2 import crossproduct, distnorm, divzero, facetcenter, getarea, hull_dim, inthresholds, \
    maxsimplex, outerinner, printmatrix, printpoints, sethalfspace
from qhull_libqhull import errexit2, printsummary
from qhull_mem import mem_alloc, mem_free, mem_statistics
from qhull_poly import AS_VORONOI, bool_u32, set_index_, otherfacet_, tracing, vertex_id
from qhull_poly2 import AS_CENTRUM, checkpolygon, clearcenters, facet3vertex, findgood_all, fmin_, nextridge3d, \
    point_add, pointvertex, ridge_id, triangulate
from qhull_random import strlen
from qhull_set import SETT_SIZE, elem, elem_addr, set_append, set_del, set_dellast, set_delnth, set_in, set_last, \
    set_new_delnthsorted, set_size, set_temp, \
    set_tempfree, set_temppop, set_truncate, set_unique, set_zero, set_free
from qhull_sort import sort_array, sort_set
from qhull_stat import allstatistics, collectstatistics, zadd_, printstatistics, printstats, wadd_, wmax_, zinc_, zval_

comptime AS_NONE: Int32 = 0  # qh_ASnone
comptime IDunknown: Int32 = -1  # qh_IDunknown
comptime MAXfirst = 200  # qh_MAXfirst
comptime MINradius: Float64 = 0.02  # qh_MINradius
comptime GEOMepsilon: Float64 = 2e-3  # qh_GEOMepsilon
comptime RIDGEall: Int32 = 0  # qh_RIDGEall
comptime RIDGEinner: Int32 = 1  # qh_RIDGEinner
comptime RIDGEouter: Int32 = 2  # qh_RIDGEouter
comptime ORIENTclock = 0  # qh_ORIENTclock
comptime MAXnummerge: UInt32 = 511  # qh_MAXnummerge
comptime REALdigits = 16  # qh_REALdigits

# --- helpers ---

@inline(.always)
def visitid(facet: UInt64) -> UInt32:
    return u32(facet, FACET_visitid)


@inline(.always)
def fout(qh: UInt64) -> UInt64:
    return ptr(qh, QH_fout)


@inline(.always)
def nummerge(facet: UInt64) -> UInt32:
    return bits(facet, FACET_nummerge_BIT, 9)


@inline(.always)
def coordp(p: UInt64) -> Float64:
    return load[Float64](p)


comptime PrintRidgeFn = def(UInt64, UInt64, UInt64, UInt64, UInt64, UInt32) thin abi("C")
comptime RIDGE_CALLBACK: Int32 = 1
comptime NORMAL_CALLBACK: Int32 = 2


@fieldwise_init
struct VoronoiCallback(ImplicitlyCopyable):
    var kind: Int32
    var address: UInt64

    def enabled(self) -> Bool:
        return self.kind != 0 or self.address != 0

    def invoke(self, qh: UInt64, fp: UInt64, vertex: UInt64, vertexA: UInt64, centers: UInt64,
               unbounded: UInt32) raises QhullFailure:
        if self.kind == RIDGE_CALLBACK:
            printvridge(qh, fp, vertex, vertexA, centers, unbounded)
        elif self.kind == NORMAL_CALLBACK:
            printvnorm(qh, fp, vertex, vertexA, centers, unbounded)
        else:
            var address = self.address
            var callback = Pointer(to=address).unsafe_bitcast[PrintRidgeFn]()[]
            callback(qh, fp, vertex, vertexA, centers, unbounded)


# --- io_r.c ---

def produce_output(qh: UInt64) raises QhullFailure:
    """qh_produce_output: prints the results of qhull."""
    var tempsize = set_size(qh, ptr(qh, QH_qhmem + QHMEM_tempstack))
    prepare_output(qh)
    produce_output2(qh)
    if set_size(qh, ptr(qh, QH_qhmem + QHMEM_tempstack)) != tempsize:
        fprintf(qh, 6206, cptr(ferr(qh)), cformat("qhull internal error (qh_produce_output): temporary sets not empty(%d)\n"), Int32(set_size(qh, ptr(qh, QH_qhmem + QHMEM_tempstack))))
        errexit(qh, qh_ERRqhull)


def produce_output2(qh: UInt64) raises QhullFailure:
    """qh_produce_output2: prints the results of qhull, without qh_prepare_output."""
    var tempsize = set_size(qh, ptr(qh, QH_qhmem + QHMEM_tempstack))
    _ = external_call["fflush", Int32](UInt64(0))
    if u32(qh, QH_PRINTsummary):
        printsummary(qh, ferr(qh))
    elif print_at(qh, 0) == PRINTnone:
        printsummary(qh, fout(qh))
    for i in range(Int(qh_PRINTEND)):
        printfacets(qh, fout(qh), print_at(qh, Int32(i)), ptr(qh, QH_facet_list), 0, 0)
    _ = external_call["fflush", Int32](UInt64(0))
    allstatistics(qh)
    if (u32(qh, QH_PRINTprecision) and not u32(qh, QH_MERGING)
            and (f64(qh, QH_JOGGLEmax) > REALmax / 2 or u32(qh, QH_RERUN))):
        printstats(qh, ferr(qh), Int(i32(qh, QH_qhstat + QHSTAT_precision)), out_at[Int32](0))
    if u32(qh, QH_VERIFYoutput) and (zval_(qh, Zridge) > 0 or zval_(qh, Zridgemid) > 0):
        printstats(qh, ferr(qh), Int(i32(qh, QH_qhstat + QHSTAT_vridges)), out_at[Int32](0))
    if u32(qh, QH_PRINTstatistics):
        printstatistics(qh, ferr(qh), cstr(""))
        mem_statistics(qh, ferr(qh))
        var d_1 = SETT_SIZE + (hull_dim(qh) - 1) * SETelemsize
        fprintf(qh, 8040, cptr(ferr(qh)), cformat("\
    size in bytes: merge %d ridge %d vertex %d facet %d\n\
         normal %d ridge vertices %d facet vertices or neighbors %d\n"), Int32(MERGE_SIZE), Int32(RIDGE_SIZE), Int32(VERTEX_SIZE), Int32(FACET_SIZE), Int32(i32(qh, QH_normal_size)), Int32(d_1), Int32(d_1 + SETelemsize))
    if set_size(qh, ptr(qh, QH_qhmem + QHMEM_tempstack)) != tempsize:
        fprintf(qh, 6065, cptr(ferr(qh)), cformat("qhull internal error (qh_produce_output2): temporary sets not empty(%d)\n"), Int32(set_size(qh, ptr(qh, QH_qhmem + QHMEM_tempstack))))
        errexit(qh, qh_ERRqhull)


def dfacet(qh: UInt64, id: UInt32) raises QhullFailure:
    """qh_dfacet: print facet by id, for debugging."""
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if u32(facet, FACET_id) == id:
            printfacet(qh, fout(qh), facet)
            break
        facet = ptr(facet, FACET_next)


def dvertex(qh: UInt64, id: UInt32) raises QhullFailure:
    """qh_dvertex: print vertex by id, for debugging."""
    var vertex = ptr(qh, QH_vertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        if u32(vertex, VERTEX_id) == id:
            printvertex(qh, fout(qh), vertex)
            break
        vertex = ptr(vertex, VERTEX_next)


def compare_facetarea(a: UInt64, b: UInt64) -> Int32:
    """qh_compare_facetarea: orders facets by area (non-area facets first)."""
    if not flag(a, FACET_isarea_BIT):
        return -1
    if not flag(b, FACET_isarea_BIT):
        return 1
    if f64(a, FACET_f) > f64(b, FACET_f):
        return 1
    elif f64(a, FACET_f) == f64(b, FACET_f):
        return 0
    return -1


def compare_facetvisit(a: UInt64, b: UInt64) -> Int32:
    """qh_compare_facetvisit: orders facets by visitid, or by -id if visitid is 0."""
    var i = Int32(u32(a, FACET_visitid))
    if not i:
        i = Int32(UInt32(0) - u32(a, FACET_id))
    var j = Int32(u32(b, FACET_visitid))
    if not j:
        j = Int32(UInt32(0) - u32(b, FACET_id))
    return i - j


def compare_nummerge(a: UInt64, b: UInt64) -> Int32:
    """qh_compare_nummerge: orders facets by number of merges."""
    return Int32(nummerge(a)) - Int32(nummerge(b))


def copyfilename(qh: UInt64, filename: UInt64, size: Int32, source: UInt64, length: Int32) raises QhullFailure:
    """qh_copyfilename: copy filename identified by qh_skipfilename(), remove quotes."""
    var c = load[UInt8](source)
    if length > size + 1:
        fprintf(qh, 6040, cptr(ferr(qh)), cformat("qhull error: filename is more than %d characters, %s\n"), Int32(size - 1), cptr(source))
        errexit(qh, qh_ERRinput)
    _ = external_call["strncpy", UInt64](filename, source, UInt64(Int(length)))
    store[UInt8](filename + UInt64(Int(length)), 0)
    if c == UInt8(ord("'")) or c == UInt8(ord('"')):
        var s = filename + 1
        var t = filename
        while load[UInt8](s):
            if load[UInt8](s) == c:
                if load[UInt8](s - 1) == UInt8(ord("\\")):
                    store[UInt8](t - 1, c)
            else:
                store[UInt8](t, load[UInt8](s))
                t += 1
            s += 1
        store[UInt8](t, 0)


def countfacets_one(qh: UInt64, facet: UInt64, printall: UInt32, mut numfacets: Int32, mut numsimplicial: Int32,
                    mut totneighbors: Int32, mut numridges: Int32, mut numcoplanars: Int32,
                    mut numtricoplanars: Int32) raises QhullFailure:
    """The loop body of qh_countfacets."""
    if (flag(facet, FACET_visible_BIT) and u32(qh, QH_NEWfacets)) or (not printall and skipfacet(qh, facet)):
        set_u32(facet, FACET_visitid, 0)
    else:
        numfacets += 1
        set_u32(facet, FACET_visitid, UInt32(numfacets))
        totneighbors += set_size(qh, ptr(facet, FACET_neighbors))
        if flag(facet, FACET_simplicial_BIT):
            numsimplicial += 1
            if flag(facet, FACET_keepcentrum_BIT) and flag(facet, FACET_tricoplanar_BIT):
                numtricoplanars += 1
        else:
            numridges += set_size(qh, ptr(facet, FACET_ridges))
        if ptr(facet, FACET_coplanarset):
            numcoplanars += set_size(qh, ptr(facet, FACET_coplanarset))


def countfacets(qh: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32, numfacetsp: IntOut,
                numsimplicialp: IntOut, totneighborsp: IntOut, numridgesp: IntOut, numcoplanarsp: IntOut,
                numtricoplanarsp: IntOut) raises QhullFailure:
    """qh_countfacets: count good facets for printing and set visitid (1..numfacets, 0 if skipped)."""
    var numfacets: Int32 = 0
    var numsimplicial: Int32 = 0
    var numridges: Int32 = 0
    var totneighbors: Int32 = 0
    var numcoplanars: Int32 = 0
    var numtricoplanars: Int32 = 0
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        countfacets_one(qh, facet, printall, numfacets, numsimplicial, totneighbors, numridges, numcoplanars,
                        numtricoplanars)
        facet = ptr(facet, FACET_next)
    if facets:
        var facetp = first_(facets)
        while load[UInt64](facetp):
            countfacets_one(qh, load[UInt64](facetp), printall, numfacets, numsimplicial, totneighbors,
                            numridges, numcoplanars, numtricoplanars)
            facetp += 8
    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + UInt32(numfacets) + 1)
    numfacetsp[] = numfacets
    numsimplicialp[] = numsimplicial
    totneighborsp[] = totneighbors
    numridgesp[] = numridges
    numcoplanarsp[] = numcoplanars
    numtricoplanarsp[] = numtricoplanars


def detvnorm(qh: UInt64, vertex: UInt64, vertexA: UInt64, centers: UInt64, offsetp: RealOut) raises QhullFailure -> UInt64:
    """qh_detvnorm: the normal of the separating hyperplane for the Voronoi ridge between vertex and vertexA."""
    var simplex = Array[UInt64, 1](fill=0)
    var points = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    var nearzero = Array[UInt32, 1](fill=0)
    var unbounded = False
    var numcenters: Int32 = 0
    var dim = hull_dim(qh) - 1
    var offset = Array[Float64, 1](fill=0)
    var zero = Array[Float64, 1](fill=0.0)
    var midpoint = ptr(qh, QH_gm_matrix) + UInt64(Int(hull_dim(qh)) * Int(hull_dim(qh)) * 8)  # last row
    var vpoint = ptr(vertex, VERTEX_point)
    var vpointA = ptr(vertexA, VERTEX_point)
    for k in range(Int(dim)):
        set_coord(midpoint, k, (coord(vpoint, k) + coord(vpointA, k)) / 2)
    var facetp = first_(centers)
    while load[UInt64](facetp):
        var facet = load[UInt64](facetp)
        facetp += 8
        numcenters += 1
        if not visitid(facet):
            unbounded = True
        else:
            if not ptr(facet, FACET_center):
                set_ptr(facet, FACET_center, facetcenter(qh, ptr(facet, FACET_vertices)))
            set_append(qh, out_ptr(points), ptr(facet, FACET_center))
    if numcenters > dim:
        simplex[0] = set_temp(qh, i32(qh, QH_TEMPsize))
        set_append(qh, out_ptr(simplex), vpoint)
        if unbounded:
            set_append(qh, out_ptr(simplex), midpoint)
        maxsimplex(qh, dim, points[0], 0, 0, out_ptr(simplex))
        _ = set_delnth(qh, simplex[0], 0)
    elif numcenters == dim:
        if unbounded:
            set_append(qh, out_ptr(points), midpoint)
        simplex[0] = points[0]
    else:
        fprintf(qh, 6216, cptr(ferr(qh)), cformat("qhull internal error (qh_detvnorm): too few points(%d) to compute separating plane\n"), Int32(numcenters))
        errexit(qh, qh_ERRqhull)
    var i = 0
    var gmcoord = ptr(qh, QH_gm_matrix)
    var gm_row = ptr(qh, QH_gm_row)
    var point0 = load[UInt64](first_(simplex[0]))
    var pointp = first_(simplex[0])
    while load[UInt64](pointp):
        var point = load[UInt64](pointp)
        pointp += 8
        if i32(qh, QH_IStracing) >= 4:
            var rows = Array[UInt64, 1](fill=point)  # &point
            printmatrix_one(qh, out_ptr(rows), dim)
        if point != point0:
            store[UInt64](gm_row + UInt64(8 * i), gmcoord)
            i += 1
            for k in range(Int(dim)):
                store[Float64](gmcoord, coord(point, k) - coord(point0, k))
                gmcoord += 8
    store[UInt64](gm_row + UInt64(8 * i), gmcoord)  # does not overlap midpoint, may be used later for qh_areasimplex
    var normal = gmcoord
    sethyperplane_gauss(qh, dim, gm_row, point0, 1, normal, out_ptr(offset), out_ptr(nearzero))
    var inpoint: UInt64
    if ptr(qh, QH_GOODvertexp) == vpointA:
        inpoint = vpointA
    else:
        inpoint = vpoint
    zinc_(qh, Zdistio)
    var dist = distnorm(dim, inpoint, normal, out_ptr(offset))
    if dist > 0:
        offset[0] = -offset[0]
        for k in range(Int(dim)):
            set_coord(normal, k, -coord(normal, k))
    if u32(qh, QH_VERIFYoutput) or u32(qh, QH_PRINTstatistics):
        var pid = pointid(qh, vpoint)
        var pidA = pointid(qh, vpointA)
        if not unbounded:
            zinc_(qh, Zdiststat)
            dist = distnorm(dim, midpoint, normal, out_ptr(offset))
            if dist < 0:
                dist = -dist
            zinc_(qh, Zridgemid)
            wmax_(qh, Wridgemidmax, dist)
            wadd_(qh, Wridgemid, dist)
            if tracing(qh, 4):
                fprintf(qh, 4014, cptr(ferr(qh)), cformat("qh_detvnorm: points %d %d midpoint dist %2.2g\n"), Int32(pid), Int32(pidA), Float64(dist))
            for k in range(Int(dim)):
                set_coord(midpoint, k, coord(vpointA, k) - coord(vpoint, k))  # overwrites midpoint!
            normalize2(qh, midpoint, dim, 0, 0, 0)
            var angle = distnorm(dim, midpoint, normal, out_ptr(zero))  # qh_detangle uses dim+1
            if angle < 0.0:
                angle = angle + 1.0
            else:
                angle = angle - 1.0
            if angle < 0.0:
                angle = -angle
            if tracing(qh, 4):
                fprintf(qh, 4015, cptr(ferr(qh)), cformat("qh_detvnorm: points %d %d angle %2.2g nearzero %d\n"), Int32(pid), Int32(pidA), Float64(angle), Int32(nearzero[0]))
            if nearzero[0]:
                zinc_(qh, Zridge0)
                wmax_(qh, Wridge0max, angle)
                wadd_(qh, Wridge0, angle)
            else:
                zinc_(qh, Zridgeok)
                wmax_(qh, Wridgeokmax, angle)
                wadd_(qh, Wridgeok, angle)
        if simplex[0] != points[0]:
            var point_i = 0
            var ppp = first_(points[0])
            while load[UInt64](ppp):
                var point = load[UInt64](ppp)
                ppp += 8
                if not set_in(simplex[0], point):
                    var facet = elem(centers, Int32(point_i))
                    zinc_(qh, Zdiststat)
                    dist = distnorm(dim, point, normal, out_ptr(offset))
                    if dist < 0:
                        dist = -dist
                    zinc_(qh, Zridge)
                    wmax_(qh, Wridgemax, dist)
                    wadd_(qh, Wridge, dist)
                    if tracing(qh, 4):
                        fprintf(qh, 4016, cptr(ferr(qh)), cformat("qh_detvnorm: points %d %d Voronoi vertex %d dist %2.2g\n"), Int32(pid), Int32(pidA), Int32(visitid(facet)), Float64(dist))
                point_i += 1
    offsetp[] = offset[0]
    if simplex[0] != points[0]:
        set_tempfree(qh, out_ptr(simplex))
    set_tempfree(qh, out_ptr(points))
    return normal


def detvridge(qh: UInt64, vertex: UInt64) raises QhullFailure -> UInt64:
    """qh_detvridge: the Voronoi centers (facets) of vertex's neighbors, sorted by visitid; an
    unbounded ridge gets one facet with visitid 0."""
    var centers = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    var tricenters = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    var firstinf = True
    var neighborp = first_(ptr(vertex, VERTEX_neighbors))
    while load[UInt64](neighborp):
        var neighbor = load[UInt64](neighborp)
        neighborp += 8
        if flag(neighbor, FACET_seen_BIT):
            if visitid(neighbor):
                if (not flag(neighbor, FACET_tricoplanar_BIT)
                        or set_unique(qh, out_ptr(tricenters), ptr(neighbor, FACET_center))):
                    set_append(qh, out_ptr(centers), neighbor)
            elif firstinf:
                firstinf = False
                set_append(qh, out_ptr(centers), neighbor)
    sort_set[compare_facetvisit](qh, centers[0])
    set_tempfree(qh, out_ptr(tricenters))
    return centers[0]


def detvridge3(qh: UInt64, atvertex: UInt64, vertex: UInt64) raises QhullFailure -> UInt64:
    """qh_detvridge3: the Voronoi centers of a 3-d Voronoi ridge, in adjacency order around the ridge."""
    var centers = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    var tricenters = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    var facet: UInt64 = 0
    var neighbor: UInt64
    var firstinf = True
    var neighborp = first_(ptr(atvertex, VERTEX_neighbors))
    while load[UInt64](neighborp):
        set_flag(load[UInt64](neighborp), FACET_seen2_BIT, False)
        neighborp += 8
    neighborp = first_(ptr(vertex, VERTEX_neighbors))
    neighbor = load[UInt64](neighborp)
    while neighbor:
        if not flag(neighbor, FACET_seen2_BIT):
            facet = neighbor
            break
        neighborp += 8
        neighbor = load[UInt64](neighborp)
    while facet:
        set_flag(facet, FACET_seen2_BIT, True)
        if flag(neighbor, FACET_seen_BIT):
            if visitid(facet):
                if (not flag(facet, FACET_tricoplanar_BIT)
                        or set_unique(qh, out_ptr(tricenters), ptr(facet, FACET_center))):
                    set_append(qh, out_ptr(centers), facet)
            elif firstinf:
                firstinf = False
                set_append(qh, out_ptr(centers), facet)
        neighborp = first_(ptr(facet, FACET_neighbors))
        neighbor = load[UInt64](neighborp)
        while neighbor:
            if not flag(neighbor, FACET_seen2_BIT):
                if set_in(ptr(vertex, VERTEX_neighbors), neighbor):
                    break
                else:
                    set_flag(neighbor, FACET_seen2_BIT, True)
            neighborp += 8
            neighbor = load[UInt64](neighborp)
        facet = neighbor
    if u32(qh, QH_CHECKfrequently):
        neighborp = first_(ptr(vertex, VERTEX_neighbors))
        while load[UInt64](neighborp):
            neighbor = load[UInt64](neighborp)
            neighborp += 8
            if not flag(neighbor, FACET_seen2_BIT):
                fprintf(qh, 6217, cptr(ferr(qh)), cformat("qhull internal error (qh_detvridge3): neighbors of vertex p%d are not connected at facet %d\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(facet_id(neighbor)))
                errexit(qh, qh_ERRqhull, neighbor, 0)
    neighborp = first_(ptr(atvertex, VERTEX_neighbors))
    while load[UInt64](neighborp):
        set_flag(load[UInt64](neighborp), FACET_seen2_BIT, True)
        neighborp += 8
    set_tempfree(qh, out_ptr(tricenters))
    return centers[0]


def eachvoronoi(qh: UInt64, fp: UInt64, printvridge: VoronoiCallback, atvertex: UInt64, visitall: UInt32,
                innerouter: Int32, inorder: UInt32) raises QhullFailure -> Int32:
    """qh_eachvoronoi: visit the Voronoi ridges of atvertex; calls printvridge (if not NULL) for each."""
    var unbounded = False
    var count: Int32
    var tricenters = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    var centers = Array[UInt64, 1](fill=0)
    var firstinf: Bool
    var numfacets = UInt32(i32(qh, QH_num_facets))
    var totridges: Int32 = 0
    set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
    set_flag(atvertex, VERTEX_seen_BIT, True)
    if visitall:
        var vertex = ptr(qh, QH_vertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            set_flag(vertex, VERTEX_seen_BIT, False)
            vertex = ptr(vertex, VERTEX_next)
    var neighborp = first_(ptr(atvertex, VERTEX_neighbors))
    while load[UInt64](neighborp):
        var neighbor = load[UInt64](neighborp)
        neighborp += 8
        if visitid(neighbor) < numfacets:
            set_flag(neighbor, FACET_seen_BIT, True)
    neighborp = first_(ptr(atvertex, VERTEX_neighbors))
    while load[UInt64](neighborp):
        var neighbor = load[UInt64](neighborp)
        neighborp += 8
        if not flag(neighbor, FACET_seen_BIT):
            continue
        var vertexp = first_(ptr(neighbor, FACET_vertices))
        while load[UInt64](vertexp):
            var vertex = load[UInt64](vertexp)
            vertexp += 8
            if u32(vertex, VERTEX_visitid) != u32(qh, QH_vertex_visit) and not flag(vertex, VERTEX_seen_BIT):
                set_u32(vertex, VERTEX_visitid, u32(qh, QH_vertex_visit))
                count = 0
                firstinf = True
                set_truncate(qh, tricenters[0], 0)
                var neighborAp = first_(ptr(vertex, VERTEX_neighbors))
                while load[UInt64](neighborAp):
                    var neighborA = load[UInt64](neighborAp)
                    neighborAp += 8
                    if flag(neighborA, FACET_seen_BIT):
                        if visitid(neighborA):
                            if (not flag(neighborA, FACET_tricoplanar_BIT)
                                    or set_unique(qh, out_ptr(tricenters), ptr(neighborA, FACET_center))):
                                count += 1
                        elif firstinf:
                            count += 1
                            firstinf = False
                if count >= hull_dim(qh) - 1:  # e.g., 3 for 3-d Voronoi
                    if firstinf:
                        if innerouter == RIDGEouter:
                            continue
                        unbounded = False
                    else:
                        if innerouter == RIDGEinner:
                            continue
                        unbounded = True
                    totridges += 1
                    if tracing(qh, 4):
                        fprintf(qh, 4017, cptr(ferr(qh)), cformat("qh_eachvoronoi: Voronoi ridge of %d vertices between sites %d and %d\n"), Int32(count), Int32(pointid(qh, ptr(atvertex, VERTEX_point))), Int32(pointid(qh, ptr(vertex, VERTEX_point))))
                    if printvridge.enabled():
                        if inorder and hull_dim(qh) == 3 + 1:  # 3-d Voronoi diagram
                            centers[0] = detvridge3(qh, atvertex, vertex)
                        else:
                            centers[0] = detvridge(qh, vertex)
                        printvridge.invoke(qh, fp, atvertex, vertex, centers[0], bool_u32(unbounded))
                        set_tempfree(qh, out_ptr(centers))
    neighborp = first_(ptr(atvertex, VERTEX_neighbors))
    while load[UInt64](neighborp):
        set_flag(load[UInt64](neighborp), FACET_seen_BIT, False)
        neighborp += 8
    set_tempfree(qh, out_ptr(tricenters))
    return totridges


def eachvoronoi_all(qh: UInt64, fp: UInt64, printvridge: VoronoiCallback, isUpper: UInt32, innerouter: Int32,
                    inorder: UInt32) raises QhullFailure -> Int32:
    """qh_eachvoronoi_all: visit all Voronoi ridges; returns the number of ridges."""
    var numcenters: Int32 = 1  # vertex 0 is vertex-at-infinity
    var totridges: Int32 = 0
    clearcenters(qh, AS_VORONOI)
    vertexneighbors(qh)
    if u32(qh, QH_visit_id) < UInt32(i32(qh, QH_num_facets)):
        set_u32(qh, QH_visit_id, UInt32(i32(qh, QH_num_facets)))
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        set_u32(facet, FACET_visitid, 0)
        set_flag(facet, FACET_seen_BIT, False)
        set_flag(facet, FACET_seen2_BIT, True)
        facet = ptr(facet, FACET_next)
    facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if bool_u32(flag(facet, FACET_upperdelaunay_BIT)) == isUpper:
            set_u32(facet, FACET_visitid, UInt32(numcenters))
            numcenters += 1
        facet = ptr(facet, FACET_next)
    var vertex = ptr(qh, QH_vertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        set_flag(vertex, VERTEX_seen_BIT, False)
        vertex = ptr(vertex, VERTEX_next)
    vertex = ptr(qh, QH_vertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        if not (i32(qh, QH_GOODvertex) > 0
                and Int32(pointid(qh, ptr(vertex, VERTEX_point))) + 1 != i32(qh, QH_GOODvertex)):
            totridges += eachvoronoi(qh, fp, printvridge, vertex, 0, innerouter, inorder)
        vertex = ptr(vertex, VERTEX_next)
    return totridges


def facet2point(qh: UInt64, facet: UInt64, point0: SetOut, point1: SetOut, mindist: RealOut) raises QhullFailure:
    """qh_facet2point: the two projected vertices of a 2-d facet, and the minimum distance."""
    var vertex0: UInt64
    var vertex1: UInt64
    var dist: Float64
    if bool_u32(flag(facet, FACET_toporient_BIT)) ^ ORIENTclock:
        vertex0 = elem(ptr(facet, FACET_vertices), 0)
        vertex1 = elem(ptr(facet, FACET_vertices), 1)
    else:
        vertex1 = elem(ptr(facet, FACET_vertices), 0)
        vertex0 = elem(ptr(facet, FACET_vertices), 1)
    zadd_(qh, Zdistio, 2)
    dist = distplane_value(qh, ptr(vertex0, VERTEX_point), facet)
    mindist[] = dist
    point0[] = projectpoint(qh, ptr(vertex0, VERTEX_point), facet, dist)
    dist = distplane_value(qh, ptr(vertex1, VERTEX_point), facet)
    if dist < mindist[]:
        mindist[] = dist
    point1[] = projectpoint(qh, ptr(vertex1, VERTEX_point), facet, dist)


def facetvertices_add(qh: UInt64, facet: UInt64, mut vertices: Array[UInt64, 1]) raises QhullFailure:
    var vertexp = first_(ptr(facet, FACET_vertices))
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        if u32(vertex, VERTEX_visitid) != u32(qh, QH_vertex_visit):
            set_u32(vertex, VERTEX_visitid, u32(qh, QH_vertex_visit))
            set_append(qh, out_ptr(vertices), vertex)


def facetvertices(qh: UInt64, facetlist: UInt64, facets: UInt64, allfacets: UInt32) raises QhullFailure -> UInt64:
    """qh_facetvertices: a temporary set of the vertices of facetlist and facets."""
    var vertices = Array[UInt64, 1](fill=0)
    set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
    if facetlist == ptr(qh, QH_facet_list) and allfacets and not facets:
        vertices[0] = set_temp(qh, i32(qh, QH_num_vertices))
        var vertex = ptr(qh, QH_vertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            set_u32(vertex, VERTEX_visitid, u32(qh, QH_vertex_visit))
            set_append(qh, out_ptr(vertices), vertex)
            vertex = ptr(vertex, VERTEX_next)
    else:
        vertices[0] = set_temp(qh, i32(qh, QH_TEMPsize))
        var facet = facetlist
        while facet and ptr(facet, FACET_next):
            if allfacets or not skipfacet(qh, facet):
                facetvertices_add(qh, facet, vertices)
            facet = ptr(facet, FACET_next)
    if facets:
        var facetp = first_(facets)
        while load[UInt64](facetp):
            var facet = load[UInt64](facetp)
            facetp += 8
            if allfacets or not skipfacet(qh, facet):
                facetvertices_add(qh, facet, vertices)
    return vertices[0]


def geomplanes(qh: UInt64, facet: UInt64, outerplane: RealOut, innerplane: RealOut) raises QhullFailure:
    """qh_geomplanes: the outer and inner planes for Geomview output."""
    if u32(qh, QH_MERGING) or f64(qh, QH_JOGGLEmax) < REALmax / 2:
        outerinner(qh, facet, outerplane, innerplane)
        var radius = f64(qh, QH_PRINTradius)
        if f64(qh, QH_JOGGLEmax) < REALmax / 2:
            radius -= f64(qh, QH_JOGGLEmax) * sqrt(Float64(hull_dim(qh)))  # already accounted for in qh_outerinner()
        outerplane[] += radius
        innerplane[] -= radius
        if u32(qh, QH_PRINTcoplanar) or u32(qh, QH_PRINTspheres):
            outerplane[] += f64(qh, QH_MAXabs_coord) * GEOMepsilon
            innerplane[] -= f64(qh, QH_MAXabs_coord) * GEOMepsilon
    else:
        outerplane[] = 0
        innerplane[] = 0


def markkeep(qh: UInt64, facetlist: UInt64) raises QhullFailure:
    """qh_markkeep: restrict good facets for qh.KEEParea, qh.KEEPmerge, and qh.KEEPminArea."""
    var facets = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_num_facets)))
    var count: Int32
    if tracing(qh, 2):
        fprintf(qh, 2006, cptr(ferr(qh)), cformat("qh_markkeep: only keep %d largest and/or %d most merged facets and/or min area %.2g\n"), Int32(i32(qh, QH_KEEParea)), Int32(i32(qh, QH_KEEPmerge)), Float64(f64(qh, QH_KEEPminArea)))
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        if not flag(facet, FACET_visible_BIT) and flag(facet, FACET_good_BIT):
            set_append(qh, out_ptr(facets), facet)
        facet = ptr(facet, FACET_next)
    var size = set_size(qh, facets[0])
    if i32(qh, QH_KEEParea):
        sort_array[compare_facetarea](first_(facets[0]), Int(size))
        count = size - i32(qh, QH_KEEParea)
        if count > 0:
            var facetp = first_(facets[0])
            while load[UInt64](facetp):
                set_flag(load[UInt64](facetp), FACET_good_BIT, False)
                facetp += 8
                count -= 1
                if count == 0:
                    break
    if i32(qh, QH_KEEPmerge):
        sort_array[compare_nummerge](first_(facets[0]), Int(size))
        count = size - i32(qh, QH_KEEPmerge)
        if count > 0:
            var facetp = first_(facets[0])
            while load[UInt64](facetp):
                set_flag(load[UInt64](facetp), FACET_good_BIT, False)
                facetp += 8
                count -= 1
                if count == 0:
                    break
    if f64(qh, QH_KEEPminArea) < REALmax / 2:
        var facetp = first_(facets[0])
        while load[UInt64](facetp):
            var f = load[UInt64](facetp)
            facetp += 8
            if not flag(f, FACET_isarea_BIT) or f64(f, FACET_f) < f64(qh, QH_KEEPminArea):
                set_flag(f, FACET_good_BIT, False)
    set_tempfree(qh, out_ptr(facets))
    count = 0
    facet = facetlist
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_good_BIT):
            count += 1
        facet = ptr(facet, FACET_next)
    set_i32(qh, QH_num_good, count)


def markvoronoi(qh: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32, isLowerp: BoolOut,
                numcentersp: IntOut) raises QhullFailure -> UInt64:
    """qh_markvoronoi: mark the Voronoi vertices (facet visitid) for printing; returns qh_pointvertex."""
    var numcenters: Int32 = 0
    var isLower = False
    set_i32(qh, QH_printoutnum, i32(qh, QH_printoutnum) + 1)
    clearcenters(qh, AS_VORONOI)  # in case, qh_printvdiagram2 called by user
    vertexneighbors(qh)
    var vertices = pointvertex(qh)
    if u32(qh, QH_ATinfinity):
        store[UInt64](elem_addr(vertices, i32(qh, QH_num_points) - 1), 0)
    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
    if u32(qh, QH_visit_id) < UInt32(i32(qh, QH_num_facets)):
        set_u32(qh, QH_visit_id, UInt32(i32(qh, QH_num_facets)))
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        if printall or not skipfacet(qh, facet):
            if not flag(facet, FACET_upperdelaunay_BIT):
                isLower = True
                break
        facet = ptr(facet, FACET_next)
    if facets:
        var facetp = first_(facets)
        while load[UInt64](facetp):
            var f = load[UInt64](facetp)
            facetp += 8
            if printall or not skipfacet(qh, f):
                if not flag(f, FACET_upperdelaunay_BIT):
                    isLower = True
                    break
    facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if ptr(facet, FACET_normal) and (flag(facet, FACET_upperdelaunay_BIT) == isLower):
            set_u32(facet, FACET_visitid, 0)  # facetlist or facets may overwrite
        else:
            set_u32(facet, FACET_visitid, u32(qh, QH_visit_id))
        set_flag(facet, FACET_seen_BIT, False)
        set_flag(facet, FACET_seen2_BIT, True)
        facet = ptr(facet, FACET_next)
    numcenters += 1  # qh_INFINITE
    facet = facetlist
    while facet and ptr(facet, FACET_next):
        if printall or not skipfacet(qh, facet):
            set_u32(facet, FACET_visitid, UInt32(numcenters))
            numcenters += 1
        facet = ptr(facet, FACET_next)
    if facets:
        var facetp = first_(facets)
        while load[UInt64](facetp):
            var f = load[UInt64](facetp)
            facetp += 8
            if printall or not skipfacet(qh, f):
                set_u32(f, FACET_visitid, UInt32(numcenters))
                numcenters += 1
    isLowerp[] = bool_u32(isLower)
    numcentersp[] = numcenters
    if tracing(qh, 2):
        fprintf(qh, 2007, cptr(ferr(qh)), cformat("qh_markvoronoi: isLower %d numcenters %d\n"), Int32(bool_u32(isLower)), Int32(numcenters))
    return vertices


def order_vertexneighbors(qh: UInt64, vertex: UInt64) raises QhullFailure:
    """qh_order_vertexneighbors: order facet neighbors of vertex by 2-d (orientation), 3-d (adjacency),
    or n-d (f.visitid,id)."""
    if tracing(qh, 4):
        fprintf(qh, 4018, cptr(ferr(qh)), cformat("qh_order_vertexneighbors: order facet neighbors of v%d by 2-d (orientation), 3-d (adjacency), or n-d (f.visitid,id)\n"), Int32(vertex_id(vertex)))
    if not u32(qh, QH_VERTEXneighbors):
        fprintf(qh, 6428, cptr(ferr(qh)), cformat("qhull internal error (qh_order_vertexneighbors): call qh_vertexneighbors before calling qh_order_vertexneighbors\n"))
        errexit(qh, qh_ERRqhull)
    if hull_dim(qh) == 2:
        var facetA = elem(ptr(vertex, VERTEX_neighbors), 0)
        var vertexA: UInt64
        if bool_u32(flag(facetA, FACET_toporient_BIT)) ^ ORIENTclock:
            vertexA = elem(ptr(facetA, FACET_vertices), 0)
        else:
            vertexA = elem(ptr(facetA, FACET_vertices), 1)
        if vertexA != vertex:
            var facetB = elem(ptr(vertex, VERTEX_neighbors), 1)
            store[UInt64](elem_addr(ptr(vertex, VERTEX_neighbors), 0), facetB)
            store[UInt64](elem_addr(ptr(vertex, VERTEX_neighbors), 1), facetA)
    elif hull_dim(qh) == 3:
        var newset = Array[UInt64, 1](fill=set_temp(qh, set_size(qh, ptr(vertex, VERTEX_neighbors))))
        var facet = set_dellast(ptr(vertex, VERTEX_neighbors))
        set_append(qh, out_ptr(newset), facet)
        while set_size(qh, ptr(vertex, VERTEX_neighbors)):
            var neighborp = first_(ptr(vertex, VERTEX_neighbors))
            var neighbor = load[UInt64](neighborp)
            while neighbor:
                if set_in(ptr(facet, FACET_neighbors), neighbor):
                    _ = set_del(ptr(vertex, VERTEX_neighbors), neighbor)
                    set_append(qh, out_ptr(newset), neighbor)
                    facet = neighbor
                    break
                neighborp += 8
                neighbor = load[UInt64](neighborp)
            if not neighbor:
                fprintf(qh, 6066, cptr(ferr(qh)), cformat("qhull internal error (qh_order_vertexneighbors): no neighbor of v%d for f%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet)))
                errexit(qh, qh_ERRqhull, facet, 0)
        set_free(qh, out_at[UInt64](vertex + VERTEX_neighbors))
        _ = set_temppop(qh)
        set_ptr(vertex, VERTEX_neighbors, newset[0])
    else:  # qh.hull_dim >= 4
        var numneighbors = set_size(qh, ptr(vertex, VERTEX_neighbors))
        sort_array[compare_facetvisit](first_(ptr(vertex, VERTEX_neighbors)), Int(numneighbors))


def prepare_output(qh: UInt64) raises QhullFailure:
    """qh_prepare_output: prepare for qh_produce_output2 (triangulate, good facets, area, keep, statistics)."""
    if u32(qh, QH_VORONOI):
        clearcenters(qh, AS_VORONOI)  # must be before qh_triangulate
        vertexneighbors(qh)
    if u32(qh, QH_TRIangulate) and not u32(qh, QH_hasTriangulation):
        triangulate(qh)
        if u32(qh, QH_VERIFYoutput) and not u32(qh, QH_CHECKfrequently):
            checkpolygon(qh, ptr(qh, QH_facet_list))
    findgood_all(qh, ptr(qh, QH_facet_list))
    if u32(qh, QH_GETarea):
        getarea(qh, ptr(qh, QH_facet_list))
    if i32(qh, QH_KEEParea) or i32(qh, QH_KEEPmerge) or f64(qh, QH_KEEPminArea) < REALmax / 2:
        markkeep(qh, ptr(qh, QH_facet_list))
    if u32(qh, QH_PRINTstatistics):
        collectstatistics(qh)


@inline(.always)
def real_1(qh: UInt64, fp: UInt64, msgcode: Int32, value: Float64) raises QhullFailure:
    """qh_fprintf(qh, fp, msgcode, qh_REAL_1, value)."""
    fprintf(qh, msgcode, cptr(fp), cformat("%6.16g "), Float64(value))


def printafacet_norm(qh: UInt64, fp: UInt64, facet: UInt64, offset: Float64) raises QhullFailure:
    """LABELprintnorm of qh_printafacet: the hyperplane of facet with offset."""
    if not ptr(facet, FACET_normal):
        fprintf(qh, 9017, cptr(fp), cformat("no normal for facet f%d\n"), Int32(facet_id(facet)))
        return
    var normal = ptr(facet, FACET_normal)
    if u32(qh, QH_CDDoutput):
        real_1(qh, fp, 9018, -offset)
        for k in range(Int(hull_dim(qh))):
            real_1(qh, fp, 9019, -coord(normal, k))
    else:
        for k in range(Int(hull_dim(qh))):
            real_1(qh, fp, 9020, coord(normal, k))
        real_1(qh, fp, 9021, offset)
    fprintf(qh, 9022, cptr(fp), cformat("\n"))


def printafacet_infinite(qh: UInt64, fp: UInt64) raises QhullFailure:
    """LABELprintinfinite of qh_printafacet."""
    for _ in range(Int(hull_dim(qh))):
        real_1(qh, fp, 9026, qh_INFINITE)
    fprintf(qh, 9027, cptr(fp), cformat("\n"))


@inline(.never)
def printmatrix_one(qh: UInt64, row: SetOut, dim: Int32) raises QhullFailure:
    printmatrix(qh, ferr(qh), cstr("qh_detvnorm: Voronoi vertex or midpoint"), out_addr(row), 1, dim)


@inline(.never)
def printafacet_geom(qh: UInt64, fp: UInt64, facet: UInt64, color: RealOut) raises QhullFailure:
    var colorp = out_addr(color)
    var normal = ptr(facet, FACET_normal)
    var k = Int(hull_dim(qh))
    while k > 0:
        k -= 1
        var c = (coord(normal, k) + 1.0) / 2.0
        if c < -1.0:
            c = -1.0
        if c > 1.0:
            c = 1.0
        set_coord(colorp, k, c)
    projectdim3(qh, colorp, colorp)
    if i32(qh, QH_PRINTdim) != hull_dim(qh):
        normalize2(qh, colorp, 3, 1, 0, 0)
    if hull_dim(qh) <= 2:
        printfacet2geom(qh, fp, facet, colorp)
    elif hull_dim(qh) == 3:
        if flag(facet, FACET_simplicial_BIT):
            printfacet3geom_simplicial(qh, fp, facet, colorp)
        else:
            printfacet3geom_nonsimplicial(qh, fp, facet, colorp)
    else:
        if flag(facet, FACET_simplicial_BIT):
            printfacet4geom_simplicial(qh, fp, facet, colorp)
        else:
            printfacet4geom_nonsimplicial(qh, fp, facet, colorp)


def printafacet(qh: UInt64, fp: UInt64, format: Int32, facet: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printafacet: print facet to fp in the given format (qh_PRINT)."""
    if not printall and skipfacet(qh, facet):
        return
    if flag(facet, FACET_visible_BIT) and u32(qh, QH_NEWfacets) and format != PRINTfacets:
        return
    set_i32(qh, QH_printoutnum, i32(qh, QH_printoutnum) + 1)
    if format == PRINTarea:
        if flag(facet, FACET_isarea_BIT):
            real_1(qh, fp, 9009, f64(facet, FACET_f))
            fprintf(qh, 9010, cptr(fp), cformat("\n"))
        else:
            fprintf(qh, 9011, cptr(fp), cformat("0\n"))
    elif format == PRINTcoplanars:
        fprintf(qh, 9012, cptr(fp), cformat("%d"), Int32(set_size(qh, ptr(facet, FACET_coplanarset))))
        if ptr(facet, FACET_coplanarset):
            var pointp = first_(ptr(facet, FACET_coplanarset))
            while load[UInt64](pointp):
                fprintf(qh, 9013, cptr(fp), cformat(" %d"), Int32(pointid(qh, load[UInt64](pointp))))
                pointp += 8
        fprintf(qh, 9014, cptr(fp), cformat("\n"))
    elif format == PRINTcentrums:
        printcenter(qh, fp, format, 0, facet)
    elif format == PRINTfacets:
        printfacet(qh, fp, facet)
    elif format == PRINTfacets_xridge:
        printfacetheader(qh, fp, facet)
    elif format == PRINTgeom:  # either 2 , 3, or 4-d by qh_printbegin
        if not ptr(facet, FACET_normal):
            return
        var color = Array[Float64, 4](fill=0.0)
        printafacet_geom(qh, fp, facet, out_ptr(color))
    elif format == PRINTids:
        fprintf(qh, 9015, cptr(fp), cformat("%d\n"), Int32(facet_id(facet)))
    elif format == PRINTincidences or format == PRINToff or format == PRINTtriangles:
        if hull_dim(qh) == 3 and format != PRINTtriangles:
            printfacet3vertex(qh, fp, facet, format)
        elif flag(facet, FACET_simplicial_BIT) or hull_dim(qh) == 2 or format == PRINToff:
            printfacetNvertex_simplicial(qh, fp, facet, format)
        else:
            var id = i32(qh, QH_printoutvar)
            set_i32(qh, QH_printoutvar, id + 1)
            printfacetNvertex_nonsimplicial(qh, fp, facet, id, format)
    elif format == PRINTinner:
        var innerplane = Array[Float64, 1](fill=0)
        outerinner(qh, facet, out_at[Float64](0), out_ptr(innerplane))
        printafacet_norm(qh, fp, facet, f64(facet, FACET_offset) - innerplane[0])
    elif format == PRINTmerges:
        fprintf(qh, 9016, cptr(fp), cformat("%d\n"), Int32(nummerge(facet)))
    elif format == PRINTnormals:
        printafacet_norm(qh, fp, facet, f64(facet, FACET_offset))
    elif format == PRINTouter:
        var outerplane = Array[Float64, 1](fill=0)
        outerinner(qh, facet, out_ptr(outerplane), out_at[Float64](0))
        printafacet_norm(qh, fp, facet, f64(facet, FACET_offset) - outerplane[0])
    elif format == PRINTmathematica or format == PRINTmaple:  # either 2 or 3-d by qh_printbegin
        var notfirst = i32(qh, QH_printoutvar)
        set_i32(qh, QH_printoutvar, notfirst + 1)
        if hull_dim(qh) == 2:
            printfacet2math(qh, fp, facet, format, notfirst)
        else:
            printfacet3math(qh, fp, facet, format, notfirst)
    elif format == PRINTneighbors:
        fprintf(qh, 9023, cptr(fp), cformat("%d"), Int32(set_size(qh, ptr(facet, FACET_neighbors))))
        var neighborp = first_(ptr(facet, FACET_neighbors))
        while load[UInt64](neighborp):
            var neighbor = load[UInt64](neighborp)
            neighborp += 8
            var value: UInt32
            if visitid(neighbor):
                value = visitid(neighbor) - 1
            else:
                value = UInt32(0) - u32(neighbor, FACET_id)
            fprintf(qh, 9024, cptr(fp), cformat(" %d"), Int32(value))
        fprintf(qh, 9025, cptr(fp), cformat("\n"))
    elif format == PRINTpointintersect:
        if not ptr(qh, QH_feasible_point):
            fprintf(qh, 6067, cptr(ferr(qh)), cformat("qhull input error (qh_printafacet): option 'Fp' needs qh->feasible_point\n"))
            errexit(qh, qh_ERRinput)
        if f64(facet, FACET_offset) > 0:
            printafacet_infinite(qh, fp)
            return
        var point = mem_alloc(qh, i32(qh, QH_normal_size))
        var coordp = point
        var normp = ptr(facet, FACET_normal)
        var feasiblep = ptr(qh, QH_feasible_point)
        if f64(facet, FACET_offset) < -f64(qh, QH_MINdenom):
            for _ in range(Int(hull_dim(qh))):
                store[Float64](coordp, (load[Float64](normp) / -f64(facet, FACET_offset)) + load[Float64](feasiblep))
                coordp += 8
                normp += 8
                feasiblep += 8
        else:
            var zerodiv = Array[UInt32, 1](fill=0)
            for _ in range(Int(hull_dim(qh))):
                store[Float64](coordp, divzero(load[Float64](normp), f64(facet, FACET_offset),
                                               f64(qh, QH_MINdenom_1), out_ptr(zerodiv)) + load[Float64](feasiblep))
                coordp += 8
                normp += 8
                feasiblep += 8
                if zerodiv[0]:
                    mem_free(qh, point, i32(qh, QH_normal_size))
                    printafacet_infinite(qh, fp)
                    return
        printpoint(qh, fp, 0, point)
        mem_free(qh, point, i32(qh, QH_normal_size))
    elif format == PRINTpointnearest:
        if ptr(facet, FACET_coplanarset):
            var pointp = first_(ptr(facet, FACET_coplanarset))
            while load[UInt64](pointp):
                var point = load[UInt64](pointp)
                pointp += 8
                var dist = Array[Float64, 1](fill=0)
                var vertex = nearvertex(qh, facet, point, out_ptr(dist))
                var id = pointid(qh, ptr(vertex, VERTEX_point))
                var id2 = pointid(qh, point)
                fprintf(qh, 9028, cptr(fp), cformat("%d %d %d %6.16g \n"), Int32(id), Int32(id2), Int32(facet_id(facet)), Float64(dist[0]))
    elif format == PRINTpoints:  # VORONOI only by qh_printbegin
        if u32(qh, QH_CDDoutput):
            fprintf(qh, 9029, cptr(fp), cformat("1 "))
        printcenter(qh, fp, format, 0, facet)
    elif format == PRINTvertices:
        fprintf(qh, 9030, cptr(fp), cformat("%d"), Int32(set_size(qh, ptr(facet, FACET_vertices))))
        var vertexp = first_(ptr(facet, FACET_vertices))
        while load[UInt64](vertexp):
            fprintf(qh, 9031, cptr(fp), cformat(" %d"), Int32(pointid(qh, ptr(load[UInt64](vertexp), VERTEX_point))))
            vertexp += 8
        fprintf(qh, 9032, cptr(fp), cformat("\n"))


def printbegin_noformat(qh: UInt64) raises QhullFailure:
    """LABELnoformat of qh_printbegin."""
    fprintf(qh, 6068, cptr(ferr(qh)), cformat("qhull internal error (qh_printbegin): can not use this format for dimension %d\n"), Int32(hull_dim(qh)))
    errexit(qh, qh_ERRqhull)


@inline(.always)
def commands(qh: UInt64) -> Tuple[Int64, Int64]:
    """qh->rbox_command, qh->qhull_command as %s arguments."""
    return (Int64(qh + UInt64(QH_rbox_command)), Int64(qh + UInt64(QH_qhull_command)))


def printbegin_coplanars(qh: UInt64, fp: UInt64, facet: UInt64, printall: UInt32) raises QhullFailure:
    """The facet loop body for qh.PRINTcoplanar and qh.PRINTcentrums in qh_printbegin (qh_PRINTgeom)."""
    if not printall and skipfacet(qh, facet):
        return
    if not ptr(facet, FACET_normal):
        return
    if u32(qh, QH_PRINTcentrums) and i32(qh, QH_PRINTdim) <= 3:
        printcentrum(qh, fp, facet, f64(qh, QH_PRINTcradius))
    if not u32(qh, QH_PRINTcoplanar):
        return
    if ptr(facet, FACET_coplanarset):
        var pointp = first_(ptr(facet, FACET_coplanarset))
        while load[UInt64](pointp):
            printpointvect2(qh, fp, load[UInt64](pointp), ptr(facet, FACET_normal), 0, f64(qh, QH_PRINTradius))
            pointp += 8
    if ptr(facet, FACET_outsideset):
        var pointp = first_(ptr(facet, FACET_outsideset))
        while load[UInt64](pointp):
            printpointvect2(qh, fp, load[UInt64](pointp), ptr(facet, FACET_normal), 0, f64(qh, QH_PRINTradius))
            pointp += 8


def printbegin_point(qh: UInt64, fp: UInt64, point: UInt64) raises QhullFailure:
    """A point of the qh.PRINTdots VECT in qh_printbegin."""
    if i32(qh, QH_PRINTdim) == 4:
        printpoint(qh, fp, 0, point)
    else:
        printpoint3(qh, fp, point)


def printbegin_geom(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """The qh_PRINTgeom case of qh_printbegin."""
    if hull_dim(qh) > 4:  # qh_initqhull_globals also checks
        printbegin_noformat(qh)
        return
    if u32(qh, QH_VORONOI) and hull_dim(qh) > 3:  # PRINTdim == DROPdim == hull_dim-1
        printbegin_noformat(qh)
        return
    if hull_dim(qh) == 2 and (u32(qh, QH_PRINTridges) or u32(qh, QH_DOintersections)):
        fprintf(qh, 7049, cptr(ferr(qh)), cformat("qhull warning: output for ridges and intersections not implemented in 2-d\n"))
    if hull_dim(qh) == 4 and (u32(qh, QH_PRINTinner) or u32(qh, QH_PRINTouter)
                              or (i32(qh, QH_PRINTdim) == 4 and u32(qh, QH_PRINTcentrums))):
        fprintf(qh, 7050, cptr(ferr(qh)), cformat("qhull warning: output for outer/inner planes and centrums not implemented in 4-d\n"))
    if i32(qh, QH_PRINTdim) == 4 and u32(qh, QH_PRINTspheres):
        fprintf(qh, 7051, cptr(ferr(qh)), cformat("qhull warning: output for vertices not implemented in 4-d\n"))
    if i32(qh, QH_PRINTdim) == 4 and u32(qh, QH_DOintersections) and u32(qh, QH_PRINTnoplanes):
        fprintf(qh, 7052, cptr(ferr(qh)), cformat("qhull warning: 'Gnh' generates no output in 4-d\n"))
    var cmd = commands(qh)
    if i32(qh, QH_PRINTdim) == 2:
        fprintf(qh, 9036, cptr(fp), cformat("{appearance {linewidth 3} LIST # %s | %s\n"), cptr(cmd[0]), cptr(cmd[1]))
    elif i32(qh, QH_PRINTdim) == 3:
        fprintf(qh, 9037, cptr(fp), cformat("{appearance {+edge -evert linewidth 2} LIST # %s | %s\n"), cptr(cmd[0]), cptr(cmd[1]))
    elif i32(qh, QH_PRINTdim) == 4:
        set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
        var num = Array[Int32, 1](fill=0)
        var facet = facetlist
        while facet and ptr(facet, FACET_next):  # get number of ridges to be printed
            printend4geom(qh, 0, facet, out_ptr(num), printall)
            facet = ptr(facet, FACET_next)
        if facets:
            var facetp = first_(facets)
            while load[UInt64](facetp):
                printend4geom(qh, 0, load[UInt64](facetp), out_ptr(num), printall)
                facetp += 8
        set_i32(qh, QH_ridgeoutnum, num[0])
        set_i32(qh, QH_printoutvar, 0)  # counts number of ridges in output
        fprintf(qh, 9038, cptr(fp), cformat("LIST # %s | %s\n"), cptr(cmd[0]), cptr(cmd[1]))
    if u32(qh, QH_PRINTdots):
        set_i32(qh, QH_printoutnum, i32(qh, QH_printoutnum) + 1)
        var num = i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points))
        if u32(qh, QH_DELAUNAY) and u32(qh, QH_ATinfinity):
            num -= 1
        if i32(qh, QH_PRINTdim) == 4:
            fprintf(qh, 9039, cptr(fp), cformat("4VECT %d %d 1\n"), Int32(num), Int32(num))
        else:
            fprintf(qh, 9040, cptr(fp), cformat("VECT %d %d 1\n"), Int32(num), Int32(num))
        var i = num
        while i > 0:
            i -= 1
            if i % 20 == 0:
                fprintf(qh, 9041, cptr(fp), cformat("\n"))
            fprintf(qh, 9042, cptr(fp), cformat("1 "))
        fprintf(qh, 9043, cptr(fp), cformat("# 1 point per line\n1 "))
        i = num - 1
        while i > 0:  # num at least 3 for D2
            i -= 1
            if i % 20 == 0:
                fprintf(qh, 9044, cptr(fp), cformat("\n"))
            fprintf(qh, 9045, cptr(fp), cformat("0 "))
        fprintf(qh, 9046, cptr(fp), cformat("# 1 color for all\n"))
        var point = ptr(qh, QH_first_point)
        var pointtemp = point + UInt64(8 * Int(hull_dim(qh)) * Int(i32(qh, QH_num_points)))
        while point < pointtemp:
            if (not u32(qh, QH_DELAUNAY) or not u32(qh, QH_ATinfinity)
                    or pointid(qh, point) != Int64(i32(qh, QH_num_points) - 1)):
                printbegin_point(qh, fp, point)
            point += UInt64(8 * Int(hull_dim(qh)))
        if ptr(qh, QH_other_points):
            var pointp = first_(ptr(qh, QH_other_points))
            while load[UInt64](pointp):
                printbegin_point(qh, fp, load[UInt64](pointp))
                pointp += 8
        fprintf(qh, 9047, cptr(fp), cformat("0 1 1 1  # color of points\n"))
    if i32(qh, QH_PRINTdim) == 4 and not u32(qh, QH_PRINTnoplanes):
        # 4dview loads up multiple 4OFF objects slowly
        fprintf(qh, 9048, cptr(fp), cformat("4OFF %d %d 1\n"), Int32(3 * i32(qh, QH_ridgeoutnum)), Int32(i32(qh, QH_ridgeoutnum)))
    set_f64(qh, QH_PRINTcradius, 2 * f64(qh, QH_DISTround))  # include test DISTround
    if u32(qh, QH_PREmerge):
        set_f64(qh, QH_PRINTcradius, fmax_(f64(qh, QH_PRINTcradius),
                                           f64(qh, QH_premerge_centrum) + f64(qh, QH_DISTround)))
    elif u32(qh, QH_POSTmerge):
        set_f64(qh, QH_PRINTcradius, fmax_(f64(qh, QH_PRINTcradius),
                                           f64(qh, QH_postmerge_centrum) + f64(qh, QH_DISTround)))
    set_f64(qh, QH_PRINTradius, f64(qh, QH_PRINTcradius))
    if u32(qh, QH_PRINTspheres) + u32(qh, QH_PRINTcoplanar):
        set_f64(qh, QH_PRINTradius, fmax_(f64(qh, QH_PRINTradius), f64(qh, QH_MAXabs_coord) * MINradius))
    if f64(qh, QH_premerge_cos) < REALmax / 2:
        set_f64(qh, QH_PRINTradius, fmax_(f64(qh, QH_PRINTradius),
                                          (1 - f64(qh, QH_premerge_cos)) * f64(qh, QH_MAXabs_coord)))
    elif not u32(qh, QH_PREmerge) and u32(qh, QH_POSTmerge) and f64(qh, QH_postmerge_cos) < REALmax / 2:
        set_f64(qh, QH_PRINTradius, fmax_(f64(qh, QH_PRINTradius),
                                          (1 - f64(qh, QH_postmerge_cos)) * f64(qh, QH_MAXabs_coord)))
    set_f64(qh, QH_PRINTradius, fmax_(f64(qh, QH_PRINTradius), f64(qh, QH_MINvisible)))
    if f64(qh, QH_JOGGLEmax) < REALmax / 2:
        set_f64(qh, QH_PRINTradius, f64(qh, QH_PRINTradius) + f64(qh, QH_JOGGLEmax) * sqrt(Float64(hull_dim(qh))))
    if i32(qh, QH_PRINTdim) != 4 and (u32(qh, QH_PRINTcoplanar) or u32(qh, QH_PRINTspheres)
                                      or u32(qh, QH_PRINTcentrums)):
        var vertices = Array[UInt64, 1](fill=facetvertices(qh, facetlist, facets, printall))
        if u32(qh, QH_PRINTspheres) and i32(qh, QH_PRINTdim) <= 3:
            printspheres(qh, fp, vertices[0], f64(qh, QH_PRINTradius))
        if u32(qh, QH_PRINTcoplanar) or u32(qh, QH_PRINTcentrums):
            set_u32(qh, QH_firstcentrum, 1)
            if u32(qh, QH_PRINTcoplanar) and not u32(qh, QH_PRINTspheres):
                var vertexp = first_(vertices[0])
                while load[UInt64](vertexp):
                    printpointvect2(qh, fp, ptr(load[UInt64](vertexp), VERTEX_point), 0, ptr(qh, QH_interior_point),
                                    f64(qh, QH_PRINTradius))
                    vertexp += 8
            var facet = facetlist
            while facet and ptr(facet, FACET_next):
                printbegin_coplanars(qh, fp, facet, printall)
                facet = ptr(facet, FACET_next)
            if facets:
                var facetp = first_(facets)
                while load[UInt64](facetp):
                    printbegin_coplanars(qh, fp, load[UInt64](facetp), printall)
                    facetp += 8
        set_tempfree(qh, out_ptr(vertices))
    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)  # for printing hyperplane intersections


def printbegin(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printbegin: print header for all output formats."""
    var numfacets = Array[Int32, 1](fill=0)
    var numsimplicial = Array[Int32, 1](fill=0)
    var totneighbors = Array[Int32, 1](fill=0)
    var numridges = Array[Int32, 1](fill=0)
    var numcoplanars = Array[Int32, 1](fill=0)
    var numtricoplanars = Array[Int32, 1](fill=0)
    set_i32(qh, QH_printoutnum, 0)
    countfacets(qh, facetlist, facets, printall, out_ptr(numfacets), out_ptr(numsimplicial), out_ptr(totneighbors),
                out_ptr(numridges), out_ptr(numcoplanars), out_ptr(numtricoplanars))
    var cmd = commands(qh)
    if format == PRINTnone:
        pass
    elif format == PRINTarea:
        fprintf(qh, 9033, cptr(fp), cformat("%d\n"), Int32(numfacets[0]))
    elif format == PRINTcoplanars:
        fprintf(qh, 9034, cptr(fp), cformat("%d\n"), Int32(numfacets[0]))
    elif format == PRINTcentrums:
        if i32(qh, QH_CENTERtype) == AS_NONE:
            clearcenters(qh, AS_CENTRUM)
        fprintf(qh, 9035, cptr(fp), cformat("%d\n%d\n"), Int32(hull_dim(qh)), Int32(numfacets[0]))
    elif format == PRINTfacets or format == PRINTfacets_xridge:
        if facetlist:
            printvertexlist(qh, fp, cstr("Vertices and facets:\n"), facetlist, facets, printall)
    elif format == PRINTgeom:
        printbegin_geom(qh, fp, facetlist, facets, printall)
    elif format == PRINTids:
        fprintf(qh, 9049, cptr(fp), cformat("%d\n"), Int32(numfacets[0]))
    elif format == PRINTincidences:
        if u32(qh, QH_VORONOI) and u32(qh, QH_PRINTprecision):
            fprintf(qh, 7053, cptr(ferr(qh)), cformat("qhull warning: input sites of Delaunay regions (option 'i').  Use option 'p' or 'o' for Voronoi centers.  Disable warning with option 'Pp'\n"))
        set_i32(qh, QH_printoutvar, Int32(u32(qh, QH_vertex_id)))  # centrum id for 4-d+, non-simplicial facets
        if hull_dim(qh) <= 3:
            fprintf(qh, 9050, cptr(fp), cformat("%d\n"), Int32(numfacets[0]))
        else:
            fprintf(qh, 9051, cptr(fp), cformat("%d\n"), Int32(numsimplicial[0] + numridges[0]))
    elif format == PRINTinner or format == PRINTnormals or format == PRINTouter:
        if u32(qh, QH_CDDoutput):
            fprintf(qh, 9052, cptr(fp), cformat("%s | %s\nbegin\n    %d %d real\n"), cptr(cmd[0]), cptr(cmd[1]), Int32(numfacets[0]), Int32(hull_dim(qh) + 1))
        else:
            fprintf(qh, 9053, cptr(fp), cformat("%d\n%d\n"), Int32(hull_dim(qh) + 1), Int32(numfacets[0]))
    elif format == PRINTmathematica or format == PRINTmaple:
        if hull_dim(qh) > 3:  # qh_initbuffers also checks
            printbegin_noformat(qh)
            return
        if u32(qh, QH_VORONOI):
            fprintf(qh, 7054, cptr(ferr(qh)), cformat("qhull warning: output is the Delaunay triangulation\n"))
        if format == PRINTmaple:
            if hull_dim(qh) == 2:
                fprintf(qh, 9054, cptr(fp), cformat("PLOT(CURVES(\n"))
            else:
                fprintf(qh, 9055, cptr(fp), cformat("PLOT3D(POLYGONS(\n"))
        else:
            fprintf(qh, 9056, cptr(fp), cformat("{\n"))
        set_i32(qh, QH_printoutvar, 0)  # counts number of facets for notfirst
    elif format == PRINTmerges:
        fprintf(qh, 9057, cptr(fp), cformat("%d\n"), Int32(numfacets[0]))
    elif format == PRINTpointintersect:
        fprintf(qh, 9058, cptr(fp), cformat("%d\n%d\n"), Int32(hull_dim(qh)), Int32(numfacets[0]))
    elif format == PRINTneighbors:
        fprintf(qh, 9059, cptr(fp), cformat("%d\n"), Int32(numfacets[0]))
    elif format == PRINToff or format == PRINTtriangles:
        if u32(qh, QH_VORONOI):
            printbegin_noformat(qh)
            return
        var num = hull_dim(qh)
        if format == PRINToff or hull_dim(qh) == 2:
            fprintf(qh, 9060, cptr(fp), cformat("%d\n%d %d %d\n"), Int32(num), Int32(i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points))), Int32(numfacets[0]), Int32(totneighbors[0] / 2))
        else:  # qh_PRINTtriangles
            set_i32(qh, QH_printoutvar, i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points)))  # first centrum
            if u32(qh, QH_DELAUNAY):
                num -= 1  # drop last dimension
            fprintf(qh, 9061, cptr(fp), cformat("%d\n%d %d %d\n"), Int32(num), Int32(i32(qh, QH_printoutvar) + numfacets[0] - numsimplicial[0]), Int32(numsimplicial[0] + numridges[0]), Int32(totneighbors[0] / 2))
        var point = ptr(qh, QH_first_point)
        var pointtemp = point + UInt64(8 * Int(hull_dim(qh)) * Int(i32(qh, QH_num_points)))
        while point < pointtemp:
            printpointid(qh, fout(qh), 0, num, point, IDunknown)
            point += UInt64(8 * Int(hull_dim(qh)))
        if ptr(qh, QH_other_points):
            var pointp = first_(ptr(qh, QH_other_points))
            while load[UInt64](pointp):
                printpointid(qh, fout(qh), 0, num, load[UInt64](pointp), IDunknown)
                pointp += 8
        if format == PRINTtriangles and hull_dim(qh) > 2:
            var facet = ptr(qh, QH_facet_list)
            while facet and ptr(facet, FACET_next):
                if not flag(facet, FACET_simplicial_BIT) and visitid(facet):
                    printcenter(qh, fout(qh), format, 0, facet)
                facet = ptr(facet, FACET_next)
    elif format == PRINTpointnearest:
        fprintf(qh, 9062, cptr(fp), cformat("%d\n"), Int32(numcoplanars[0]))
    elif format == PRINTpoints:
        if not u32(qh, QH_VORONOI):
            printbegin_noformat(qh)
            return
        if u32(qh, QH_CDDoutput):
            fprintf(qh, 9063, cptr(fp), cformat("%s | %s\nbegin\n%d %d real\n"), cptr(cmd[0]), cptr(cmd[1]), Int32(numfacets[0]), Int32(hull_dim(qh)))
        else:
            fprintf(qh, 9064, cptr(fp), cformat("%d\n%d\n"), Int32(hull_dim(qh) - 1), Int32(numfacets[0]))
    elif format == PRINTvertices:
        fprintf(qh, 9065, cptr(fp), cformat("%d\n"), Int32(numfacets[0]))
    else:  # qh_PRINTsummary, default
        printbegin_noformat(qh)


def printcenter(qh: UInt64, fp: UInt64, format: Int32, string: UInt64, facet: UInt64) raises QhullFailure:
    """qh_printcenter: print facet->center as centrum or Voronoi center."""
    var num: Int32
    if i32(qh, QH_CENTERtype) != AS_VORONOI and i32(qh, QH_CENTERtype) != AS_CENTRUM:
        return
    if string:
        fprintf(qh, 9066, cptr(fp), cformat("%s"), cptr(string))
    if i32(qh, QH_CENTERtype) == AS_VORONOI:
        num = hull_dim(qh) - 1
        if not ptr(facet, FACET_normal) or not flag(facet, FACET_upperdelaunay_BIT) or not u32(qh, QH_ATinfinity):
            if not ptr(facet, FACET_center):
                set_ptr(facet, FACET_center, facetcenter(qh, ptr(facet, FACET_vertices)))
            for k in range(Int(num)):
                real_1(qh, fp, 9067, coord(ptr(facet, FACET_center), k))
        else:
            for _ in range(Int(num)):
                real_1(qh, fp, 9068, qh_INFINITE)
    else:  # qh.CENTERtype == qh_AScentrum
        num = hull_dim(qh)
        if format == PRINTtriangles and u32(qh, QH_DELAUNAY):
            num -= 1
        if not ptr(facet, FACET_center):
            set_ptr(facet, FACET_center, getcentrum(qh, facet))
        for k in range(Int(num)):
            real_1(qh, fp, 9069, coord(ptr(facet, FACET_center), k))
    if format == PRINTgeom and num == 2:
        fprintf(qh, 9070, cptr(fp), cformat(" 0\n"))
    else:
        fprintf(qh, 9071, cptr(fp), cformat("\n"))


def printcentrum(qh: UInt64, fp: UInt64, facet: UInt64, radius: Float64) raises QhullFailure:
    """qh_printcentrum: print centrum of facet as a Geomview 3-d object."""
    var buf = Array[Float64, 15](fill=0.0)
    printcentrum_impl(qh, fp, facet, radius, out_ptr(buf))


@inline(.never)
def printcentrum_impl(qh: UInt64, fp: UInt64, facet: UInt64, radius: Float64, buf: RealOut) raises QhullFailure:
    var centrum: UInt64
    var tempcentrum = False
    var xaxis = out_addr(buf)  # xaxis[4], yaxis[4], normal[4], green[3]
    var yaxis = xaxis + 32
    var normal = xaxis + 64
    var green = xaxis + 96
    set_coord(green, 1, 1)  # {0, 1, 0}
    var dist: Float64
    if i32(qh, QH_CENTERtype) == AS_CENTRUM:
        if not ptr(facet, FACET_center):
            set_ptr(facet, FACET_center, getcentrum(qh, facet))
        centrum = ptr(facet, FACET_center)
    else:
        centrum = getcentrum(qh, facet)
        tempcentrum = True
    fprintf(qh, 9072, cptr(fp), cformat("{appearance {-normal -edge normscale 0} "))
    if u32(qh, QH_firstcentrum):
        set_u32(qh, QH_firstcentrum, 0)
        fprintf(qh, 9073, cptr(fp), cformat("{INST geom { define centrum CQUAD  # f%d\n\
-0.3 -0.3 0.0001     0 0 1 1\n\
 0.3 -0.3 0.0001     0 0 1 1\n\
 0.3  0.3 0.0001     0 0 1 1\n\
-0.3  0.3 0.0001     0 0 1 1 } transform { \n"), Int32(facet_id(facet)))
    else:
        fprintf(qh, 9074, cptr(fp), cformat("{INST geom { : centrum } transform { # f%d\n"), Int32(facet_id(facet)))
    var apex = elem(ptr(facet, FACET_vertices), 0)
    dist = distplane_value(qh, ptr(apex, VERTEX_point), facet)
    var projpt = projectpoint(qh, ptr(apex, VERTEX_point), facet, dist)
    var k = Int(hull_dim(qh))
    while k > 0:
        k -= 1
        set_coord(xaxis, k, coord(projpt, k) - coord(centrum, k))
        set_coord(normal, k, coord(ptr(facet, FACET_normal), k))
    if hull_dim(qh) == 2:
        set_coord(xaxis, 2, 0)
        set_coord(normal, 2, 0)
    elif hull_dim(qh) == 4:
        projectdim3(qh, xaxis, xaxis)
        projectdim3(qh, normal, normal)
        normalize2(qh, normal, i32(qh, QH_PRINTdim), 1, 0, 0)
    crossproduct(3, xaxis, normal, yaxis)
    fprintf(qh, 9075, cptr(fp), cformat("%8.4g %8.4g %8.4g 0\n"), Float64(coord(xaxis, 0)), Float64(coord(xaxis, 1)), Float64(coord(xaxis, 2)))
    fprintf(qh, 9076, cptr(fp), cformat("%8.4g %8.4g %8.4g 0\n"), Float64(coord(yaxis, 0)), Float64(coord(yaxis, 1)), Float64(coord(yaxis, 2)))
    fprintf(qh, 9077, cptr(fp), cformat("%8.4g %8.4g %8.4g 0\n"), Float64(coord(normal, 0)), Float64(coord(normal, 1)), Float64(coord(normal, 2)))
    printpoint3(qh, fp, centrum)
    fprintf(qh, 9078, cptr(fp), cformat("1 }}}\n"))
    mem_free(qh, projpt, i32(qh, QH_normal_size))
    printpointvect(qh, fp, centrum, ptr(facet, FACET_normal), 0, radius, green)
    if tempcentrum:
        mem_free(qh, centrum, i32(qh, QH_normal_size))


def printend(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printend: print trailer for all output formats."""
    if not i32(qh, QH_printoutnum):
        fprintf(qh, 7055, cptr(ferr(qh)), cformat("qhull warning: no facets printed\n"))
    if format == PRINTgeom:
        if hull_dim(qh) == 4 and i32(qh, QH_DROPdim) < 0 and not u32(qh, QH_PRINTnoplanes):
            set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
            var num = Array[Int32, 1](fill=0)
            var facet = facetlist
            while facet and ptr(facet, FACET_next):
                printend4geom(qh, fp, facet, out_ptr(num), printall)
                facet = ptr(facet, FACET_next)
            if facets:
                var facetp = first_(facets)
                while load[UInt64](facetp):
                    printend4geom(qh, fp, load[UInt64](facetp), out_ptr(num), printall)
                    facetp += 8
            if num[0] != i32(qh, QH_ridgeoutnum) or i32(qh, QH_printoutvar) != i32(qh, QH_ridgeoutnum):
                fprintf(qh, 6069, cptr(ferr(qh)), cformat("qhull internal error (qh_printend): number of ridges %d != number printed %d and at end %d\n"), Int32(i32(qh, QH_ridgeoutnum)), Int32(i32(qh, QH_printoutvar)), Int32(num[0]))
                errexit(qh, qh_ERRqhull)
        else:
            fprintf(qh, 9079, cptr(fp), cformat("}\n"))
    elif format == PRINTinner or format == PRINTnormals or format == PRINTouter:
        if u32(qh, QH_CDDoutput):
            fprintf(qh, 9080, cptr(fp), cformat("end\n"))
    elif format == PRINTmaple:
        fprintf(qh, 9081, cptr(fp), cformat("));\n"))
    elif format == PRINTmathematica:
        fprintf(qh, 9082, cptr(fp), cformat("}\n"))
    elif format == PRINTpoints:
        if u32(qh, QH_CDDoutput):
            fprintf(qh, 9083, cptr(fp), cformat("end\n"))


def printend4geom(qh: UInt64, fp: UInt64, facet: UInt64, nump: IntOut, printall: UInt32) raises QhullFailure:
    """qh_printend4geom: helper for qh_printbegin/printend: count or print the 4-d Geomview ridges of facet."""
    var color = Array[Float64, 3](fill=0.0)
    var num = nump[]
    if not printall and skipfacet(qh, facet):
        return
    if u32(qh, QH_PRINTnoplanes) or (flag(facet, FACET_visible_BIT) and u32(qh, QH_NEWfacets)):
        return
    if not ptr(facet, FACET_normal):
        return
    if fp:
        for i in range(3):
            var c = (coord(ptr(facet, FACET_normal), i) + 1.0) / 2.0
            if c < -1.0:
                c = -1.0
            if c > 1.0:
                c = 1.0
            color[i] = c
    set_u32(facet, FACET_visitid, u32(qh, QH_visit_id))
    if flag(facet, FACET_simplicial_BIT):
        var neighborp = first_(ptr(facet, FACET_neighbors))
        while load[UInt64](neighborp):
            var neighbor = load[UInt64](neighborp)
            neighborp += 8
            if visitid(neighbor) != u32(qh, QH_visit_id):
                if fp:
                    fprintf(qh, 9084, cptr(fp), cformat("3 %d %d %d %8.4g %8.4g %8.4g 1 # f%d f%d\n"), Int32(3 * num), Int32(3 * num + 1), Int32(3 * num + 2), Float64(color[0]), Float64(color[1]), Float64(color[2]), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
                num += 1
    else:
        var ridgep = first_(ptr(facet, FACET_ridges))
        while load[UInt64](ridgep):
            var ridge = load[UInt64](ridgep)
            ridgep += 8
            var neighbor = otherfacet_(ridge, facet)
            if visitid(neighbor) != u32(qh, QH_visit_id):
                if fp:
                    fprintf(qh, 9085, cptr(fp), cformat("3 %d %d %d %8.4g %8.4g %8.4g 1 #r%d f%d f%d\n"), Int32(3 * num), Int32(3 * num + 1), Int32(3 * num + 2), Float64(color[0]), Float64(color[1]), Float64(color[2]), Int32(ridge_id(ridge)), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
                num += 1
    nump[] = num


def printextremes(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printextremes: print the point ids of the vertices of facetlist and facets."""
    var numpoints: Int32 = 0
    var allpoints = i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points))
    var points = Array[UInt64, 1](fill=set_temp(qh, allpoints))
    set_zero(qh, points[0], 0, allpoints)
    var vertices = Array[UInt64, 1](fill=facetvertices(qh, facetlist, facets, printall))
    var vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        var id = Int32(pointid(qh, ptr(vertex, VERTEX_point)))
        if id >= 0:
            store[UInt64](elem_addr(points[0], id), ptr(vertex, VERTEX_point))
            numpoints += 1
    set_tempfree(qh, out_ptr(vertices))
    fprintf(qh, 9086, cptr(fp), cformat("%d\n"), Int32(numpoints))
    var point_n = set_size(qh, points[0])
    for point_i in range(Int(point_n)):
        if elem(points[0], Int32(point_i)):
            fprintf(qh, 9087, cptr(fp), cformat("%d\n"), Int32(point_i))
    set_tempfree(qh, out_ptr(points))


def printextremes_2d(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printextremes_2d: print the point ids of the 2-d convex hull in counter-clockwise order."""
    var numfacets = Array[Int32, 1](fill=0)
    var numsimplicial = Array[Int32, 1](fill=0)
    var totneighbors = Array[Int32, 1](fill=0)
    var numridges = Array[Int32, 1](fill=0)
    var numcoplanars = Array[Int32, 1](fill=0)
    var numtricoplanars = Array[Int32, 1](fill=0)
    countfacets(qh, facetlist, facets, printall, out_ptr(numfacets), out_ptr(numsimplicial), out_ptr(totneighbors),
                out_ptr(numridges), out_ptr(numcoplanars), out_ptr(numtricoplanars))  # marks qh->visit_id
    var vertices = Array[UInt64, 1](fill=facetvertices(qh, facetlist, facets, printall))
    fprintf(qh, 9088, cptr(fp), cformat("%d\n"), Int32(set_size(qh, vertices[0])))
    set_tempfree(qh, out_ptr(vertices))
    if not numfacets[0]:
        return
    var facet: UInt64
    if facetlist:
        facet = facetlist
    else:
        facet = elem(facets, 0)
    var startfacet = facet
    set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
    while True:
        var vertexA: UInt64
        var vertexB: UInt64
        var nextfacet: UInt64
        if bool_u32(flag(facet, FACET_toporient_BIT)) ^ ORIENTclock:
            vertexA = elem(ptr(facet, FACET_vertices), 0)
            vertexB = elem(ptr(facet, FACET_vertices), 1)
            nextfacet = elem(ptr(facet, FACET_neighbors), 0)
        else:
            vertexA = elem(ptr(facet, FACET_vertices), 1)
            vertexB = elem(ptr(facet, FACET_vertices), 0)
            nextfacet = elem(ptr(facet, FACET_neighbors), 1)
        if visitid(facet) == u32(qh, QH_visit_id):
            fprintf(qh, 6218, cptr(ferr(qh)), cformat("qhull internal error (qh_printextremes_2d): loop in facet list.  facet %d nextfacet %d\n"), Int32(facet_id(facet)), Int32(facet_id(nextfacet)))
            errexit2(qh, qh_ERRqhull, facet, nextfacet)
        if visitid(facet):
            if u32(vertexA, VERTEX_visitid) != u32(qh, QH_vertex_visit):
                set_u32(vertexA, VERTEX_visitid, u32(qh, QH_vertex_visit))
                fprintf(qh, 9089, cptr(fp), cformat("%d\n"), Int32(pointid(qh, ptr(vertexA, VERTEX_point))))
            if u32(vertexB, VERTEX_visitid) != u32(qh, QH_vertex_visit):
                set_u32(vertexB, VERTEX_visitid, u32(qh, QH_vertex_visit))
                fprintf(qh, 9090, cptr(fp), cformat("%d\n"), Int32(pointid(qh, ptr(vertexB, VERTEX_point))))
        set_u32(facet, FACET_visitid, u32(qh, QH_visit_id))
        facet = nextfacet
        if not (facet and facet != startfacet):
            break


def printextremes_d(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printextremes_d: print the point ids of the vertices of upper and lower Delaunay facets."""
    var numpoints: Int32 = 0
    var vertices = Array[UInt64, 1](fill=facetvertices(qh, facetlist, facets, printall))
    vertexneighbors(qh)
    var vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        var upperseen = False
        var lowerseen = False
        var neighborp = first_(ptr(vertex, VERTEX_neighbors))
        while load[UInt64](neighborp):
            if flag(load[UInt64](neighborp), FACET_upperdelaunay_BIT):
                upperseen = True
            else:
                lowerseen = True
            neighborp += 8
        if upperseen and lowerseen:
            set_flag(vertex, VERTEX_seen_BIT, True)
            numpoints += 1
        else:
            set_flag(vertex, VERTEX_seen_BIT, False)
    fprintf(qh, 9091, cptr(fp), cformat("%d\n"), Int32(numpoints))
    vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        if flag(vertex, VERTEX_seen_BIT):
            fprintf(qh, 9092, cptr(fp), cformat("%d\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))))
    set_tempfree(qh, out_ptr(vertices))


def printfacet(qh: UInt64, fp: UInt64, facet: UInt64) raises QhullFailure:
    """qh_printfacet: prints all fields of a facet to fp."""
    printfacetheader(qh, fp, facet)
    if ptr(facet, FACET_ridges):
        printfacetridges(qh, fp, facet)


def printfacet2geom(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) raises QhullFailure:
    """qh_printfacet2geom: print facet as part of a 2-d VECT for Geomview."""
    var point0 = Array[UInt64, 1](fill=0)
    var point1 = Array[UInt64, 1](fill=0)
    var mindist = Array[Float64, 1](fill=0)
    var innerplane = Array[Float64, 1](fill=0)
    var outerplane = Array[Float64, 1](fill=0)
    facet2point(qh, facet, out_ptr(point0), out_ptr(point1), out_ptr(mindist))
    geomplanes(qh, facet, out_ptr(outerplane), out_ptr(innerplane))
    if u32(qh, QH_PRINTouter) or (not u32(qh, QH_PRINTnoplanes) and not u32(qh, QH_PRINTinner)):
        printfacet2geom_points(qh, fp, point0[0], point1[0], facet, outerplane[0], color)
    if u32(qh, QH_PRINTinner) or (not u32(qh, QH_PRINTnoplanes) and not u32(qh, QH_PRINTouter)
                                  and outerplane[0] - innerplane[0] > 2 * f64(qh, QH_MAXabs_coord) * GEOMepsilon):
        var k = 3
        while k > 0:
            k -= 1
            set_coord(color, k, 1.0 - coord(color, k))
        printfacet2geom_points(qh, fp, point0[0], point1[0], facet, innerplane[0], color)
    mem_free(qh, point1[0], i32(qh, QH_normal_size))
    mem_free(qh, point0[0], i32(qh, QH_normal_size))


def printfacet2geom_points(qh: UInt64, fp: UInt64, point1: UInt64, point2: UInt64, facet: UInt64, offset: Float64,
                           color: UInt64) raises QhullFailure:
    """qh_printfacet2geom_points: prints a 2-d facet as a VECT with 2 points at some offset."""
    var p1 = point1
    var p2 = point2
    fprintf(qh, 9093, cptr(fp), cformat("VECT 1 2 1 2 1 # f%d\n"), Int32(facet_id(facet)))
    if offset != 0.0:
        p1 = projectpoint(qh, p1, facet, -offset)
        p2 = projectpoint(qh, p2, facet, -offset)
    fprintf(qh, 9094, cptr(fp), cformat("%8.4g %8.4g %8.4g\n%8.4g %8.4g %8.4g\n"), Float64(coord(p1, 0)), Float64(coord(p1, 1)), Float64(0.0), Float64(coord(p2, 0)), Float64(coord(p2, 1)), Float64(0.0))
    if offset != 0.0:
        mem_free(qh, p1, i32(qh, QH_normal_size))
        mem_free(qh, p2, i32(qh, QH_normal_size))
    fprintf(qh, 9095, cptr(fp), cformat("%8.4g %8.4g %8.4g 1.0\n"), Float64(coord(color, 0)), Float64(coord(color, 1)), Float64(coord(color, 2)))


def reverse12_at(set: UInt64, i: Int) -> UInt64:
    """FOREACHsetelementreverse12_: the i-th element in the order 1, 0, 2, 3, ..."""
    if i == 0:
        return elem(set, 1)
    if i == 1:
        return elem(set, 0)
    return elem(set, Int32(i))


def printfacet2math(qh: UInt64, fp: UInt64, facet: UInt64, format: Int32, notfirst: Int32) raises QhullFailure:
    """qh_printfacet2math: print 2-d Maple or Mathematica output for a facet."""
    var point0 = Array[UInt64, 1](fill=0)
    var point1 = Array[UInt64, 1](fill=0)
    var mindist = Array[Float64, 1](fill=0)
    facet2point(qh, facet, out_ptr(point0), out_ptr(point1), out_ptr(mindist))
    if notfirst:
        fprintf(qh, 9096, cptr(fp), cformat(","))
    var values: Array[Float64, 4] = [coord(point0[0], 0), coord(point0[0], 1), coord(point1[0], 0), coord(point1[0], 1)]
    if format == PRINTmaple:
        fprintf(qh, 9097, cptr(fp), cformat("[[%16.8f, %16.8f], [%16.8f, %16.8f]]\n"), Float64(values[0]), Float64(values[1]), Float64(values[2]), Float64(values[3]))
    else:
        fprintf(qh, 9097, cptr(fp), cformat("Line[{{%16.8f, %16.8f}, {%16.8f, %16.8f}}]\n"), Float64(values[0]), Float64(values[1]), Float64(values[2]), Float64(values[3]))
    mem_free(qh, point1[0], i32(qh, QH_normal_size))
    mem_free(qh, point0[0], i32(qh, QH_normal_size))


def printfacet3geom_nonsimplicial(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) raises QhullFailure:
    """qh_printfacet3geom_nonsimplicial: print Geomview OFF for a 3-d nonsimplicial facet."""
    var buf = Array[Float64, 6](fill=0.0)
    printfacet3geom_nonsimplicial_impl(qh, fp, facet, color, out_ptr(buf))


@inline(.never)
def printfacet3geom_nonsimplicial_impl(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64, buf: RealOut) raises QhullFailure:
    var outerplane = Array[Float64, 1](fill=0)
    var innerplane = Array[Float64, 1](fill=0)
    var dist: Float64 = 0
    var black = out_addr(buf)  # black[3], green[3]
    var green = black + 24
    set_coord(green, 1, 1.0)
    geomplanes(qh, facet, out_ptr(outerplane), out_ptr(innerplane))
    var vertices = Array[UInt64, 1](fill=facet3vertex(qh, facet))  # oriented
    var cntvertices = set_size(qh, vertices[0])
    var projectedpoints = Array[UInt64, 1](fill=set_temp(qh, cntvertices))
    var vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        zinc_(qh, Zdistio)
        dist = distplane_value(qh, ptr(vertex, VERTEX_point), facet)
        var projpt = projectpoint(qh, ptr(vertex, VERTEX_point), facet, dist)
        set_append(qh, out_ptr(projectedpoints), projpt)
    if u32(qh, QH_PRINTouter) or (not u32(qh, QH_PRINTnoplanes) and not u32(qh, QH_PRINTinner)):
        printfacet3geom_points(qh, fp, projectedpoints[0], facet, outerplane[0], color)
    if u32(qh, QH_PRINTinner) or (not u32(qh, QH_PRINTnoplanes) and not u32(qh, QH_PRINTouter)
                                  and outerplane[0] - innerplane[0] > 2 * f64(qh, QH_MAXabs_coord) * GEOMepsilon):
        var k = 3
        while k > 0:
            k -= 1
            set_coord(color, k, 1.0 - coord(color, k))
        printfacet3geom_points(qh, fp, projectedpoints[0], facet, innerplane[0], color)
    var pointp = first_(projectedpoints[0])
    while load[UInt64](pointp):
        mem_free(qh, load[UInt64](pointp), i32(qh, QH_normal_size))
        pointp += 8
    set_tempfree(qh, out_ptr(projectedpoints))
    set_tempfree(qh, out_ptr(vertices))
    if (u32(qh, QH_DOintersections) or u32(qh, QH_PRINTridges)) and (
            not flag(facet, FACET_visible_BIT) or not u32(qh, QH_NEWfacets)):
        set_u32(facet, FACET_visitid, u32(qh, QH_visit_id))
        var ridgep = first_(ptr(facet, FACET_ridges))
        while load[UInt64](ridgep):
            var ridge = load[UInt64](ridgep)
            ridgep += 8
            var neighbor = otherfacet_(ridge, facet)
            if visitid(neighbor) != u32(qh, QH_visit_id):
                if u32(qh, QH_DOintersections):
                    printhyperplaneintersection(qh, fp, facet, neighbor, ptr(ridge, RIDGE_vertices), black)
                if u32(qh, QH_PRINTridges):
                    var vertexA = elem(ptr(ridge, RIDGE_vertices), 0)
                    var vertexB = elem(ptr(ridge, RIDGE_vertices), 1)
                    printline3geom(qh, fp, ptr(vertexA, VERTEX_point), ptr(vertexB, VERTEX_point), green)


def printfacet3geom_points(qh: UInt64, fp: UInt64, points: UInt64, facet: UInt64, offset: Float64, color: UInt64) raises QhullFailure:
    """qh_printfacet3geom_points: print a set of points (projected to offset) as a Geomview OFF polygon."""
    var n = set_size(qh, points)
    var printpoints = Array[UInt64, 1](fill=points)
    fprintf(qh, 9098, cptr(fp), cformat("{ OFF %d 1 1 # f%d\n"), Int32(n), Int32(facet_id(facet)))
    if offset != 0.0:
        printpoints[0] = set_temp(qh, n)
        var pointp = first_(points)
        while load[UInt64](pointp):
            set_append(qh, out_ptr(printpoints), projectpoint(qh, load[UInt64](pointp), facet, -offset))
            pointp += 8
    var pointp = first_(printpoints[0])
    while load[UInt64](pointp):
        var point = load[UInt64](pointp)
        pointp += 8
        for k in range(Int(hull_dim(qh))):
            if k == Int(i32(qh, QH_DROPdim)):
                fprintf(qh, 9099, cptr(fp), cformat("0 "))
            else:
                fprintf(qh, 9100, cptr(fp), cformat("%8.4g "), Float64(coord(point, k)))
        if printpoints[0] != points:
            mem_free(qh, point, i32(qh, QH_normal_size))
        fprintf(qh, 9101, cptr(fp), cformat("\n"))
    if printpoints[0] != points:
        set_tempfree(qh, out_ptr(printpoints))
    fprintf(qh, 9102, cptr(fp), cformat("%d "), Int32(n))
    for i in range(Int(n)):
        fprintf(qh, 9103, cptr(fp), cformat("%d "), Int32(i))
    fprintf(qh, 9104, cptr(fp), cformat("%8.4g %8.4g %8.4g 1.0 }\n"), Float64(coord(color, 0)), Float64(coord(color, 1)), Float64(coord(color, 2)))


def printfacet3geom_simplicial(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) raises QhullFailure:
    """qh_printfacet3geom_simplicial: print Geomview OFF for a 3-d simplicial facet."""
    var buf = Array[Float64, 6](fill=0.0)
    printfacet3geom_simplicial_impl(qh, fp, facet, color, out_ptr(buf))


@inline(.never)
def printfacet3geom_simplicial_impl(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64, buf: RealOut) raises QhullFailure:
    var outerplane = Array[Float64, 1](fill=0)
    var innerplane = Array[Float64, 1](fill=0)
    var black = out_addr(buf)  # black[3], green[3]
    var green = black + 24
    set_coord(green, 1, 1.0)
    geomplanes(qh, facet, out_ptr(outerplane), out_ptr(innerplane))
    var vertices = Array[UInt64, 1](fill=facet3vertex(qh, facet))
    var points = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    var vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        set_append(qh, out_ptr(points), ptr(load[UInt64](vertexp), VERTEX_point))
        vertexp += 8
    if u32(qh, QH_PRINTouter) or (not u32(qh, QH_PRINTnoplanes) and not u32(qh, QH_PRINTinner)):
        printfacet3geom_points(qh, fp, points[0], facet, outerplane[0], color)
    if u32(qh, QH_PRINTinner) or (not u32(qh, QH_PRINTnoplanes) and not u32(qh, QH_PRINTouter)
                                  and outerplane[0] - innerplane[0] > 2 * f64(qh, QH_MAXabs_coord) * GEOMepsilon):
        var k = 3
        while k > 0:
            k -= 1
            set_coord(color, k, 1.0 - coord(color, k))
        printfacet3geom_points(qh, fp, points[0], facet, innerplane[0], color)
    set_tempfree(qh, out_ptr(points))
    set_tempfree(qh, out_ptr(vertices))
    if (u32(qh, QH_DOintersections) or u32(qh, QH_PRINTridges)) and (
            not flag(facet, FACET_visible_BIT) or not u32(qh, QH_NEWfacets)):
        set_u32(facet, FACET_visitid, u32(qh, QH_visit_id))
        var neighborp = first_(ptr(facet, FACET_neighbors))
        while load[UInt64](neighborp):
            var neighbor = load[UInt64](neighborp)
            neighborp += 8
            if visitid(neighbor) != u32(qh, QH_visit_id):
                var ridgevertices = Array[UInt64, 1](fill=set_new_delnthsorted(
                    qh, ptr(facet, FACET_vertices), hull_dim(qh), set_index_(ptr(facet, FACET_neighbors), neighborp), 0))
                if u32(qh, QH_DOintersections):
                    printhyperplaneintersection(qh, fp, facet, neighbor, ridgevertices[0], black)
                if u32(qh, QH_PRINTridges):
                    var vertexA = elem(ridgevertices[0], 0)
                    var vertexB = elem(ridgevertices[0], 1)
                    printline3geom(qh, fp, ptr(vertexA, VERTEX_point), ptr(vertexB, VERTEX_point), green)
                set_free(qh, out_ptr(ridgevertices))


def printfacet3math(qh: UInt64, fp: UInt64, facet: UInt64, format: Int32, notfirst: Int32) raises QhullFailure:
    """qh_printfacet3math: print 3-d Maple or Mathematica output for a facet."""
    var firstpoint = True
    var dist: Float64 = 0
    if notfirst:
        fprintf(qh, 9105, cptr(fp), cformat(",\n"))
    var vertices = Array[UInt64, 1](fill=facet3vertex(qh, facet))
    var points = Array[UInt64, 1](fill=set_temp(qh, set_size(qh, vertices[0])))
    var vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        zinc_(qh, Zdistio)
        dist = distplane_value(qh, ptr(vertex, VERTEX_point), facet)
        var point = projectpoint(qh, ptr(vertex, VERTEX_point), facet, dist)
        set_append(qh, out_ptr(points), point)
    var maple = format == PRINTmaple
    if maple:
        fprintf(qh, 9106, cptr(fp), cformat("["))
    else:
        fprintf(qh, 9107, cptr(fp), cformat("Polygon[{"))
    var pointp = first_(points[0])
    while load[UInt64](pointp):
        var point = load[UInt64](pointp)
        pointp += 8
        if firstpoint:
            firstpoint = False
        else:
            fprintf(qh, 9108, cptr(fp), cformat(",\n"))
        var values: Array[Float64, 3] = [coord(point, 0), coord(point, 1), coord(point, 2)]
        if maple:
            fprintf(qh, 9109, cptr(fp), cformat("[%16.8f, %16.8f, %16.8f]"), Float64(values[0]), Float64(values[1]), Float64(values[2]))
        else:
            fprintf(qh, 9109, cptr(fp), cformat("{%16.8f, %16.8f, %16.8f}"), Float64(values[0]), Float64(values[1]), Float64(values[2]))
    pointp = first_(points[0])
    while load[UInt64](pointp):
        mem_free(qh, load[UInt64](pointp), i32(qh, QH_normal_size))
        pointp += 8
    set_tempfree(qh, out_ptr(points))
    set_tempfree(qh, out_ptr(vertices))
    if maple:
        fprintf(qh, 9110, cptr(fp), cformat("]"))
    else:
        fprintf(qh, 9110, cptr(fp), cformat("}]"))


def printfacet3vertex(qh: UInt64, fp: UInt64, facet: UInt64, format: Int32) raises QhullFailure:
    """qh_printfacet3vertex: print the oriented vertices of a 3-d facet."""
    var vertices = Array[UInt64, 1](fill=facet3vertex(qh, facet))
    if format == PRINToff:
        fprintf(qh, 9111, cptr(fp), cformat("%d "), Int32(set_size(qh, vertices[0])))
    var vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        fprintf(qh, 9112, cptr(fp), cformat("%d "), Int32(pointid(qh, ptr(load[UInt64](vertexp), VERTEX_point))))
        vertexp += 8
    fprintf(qh, 9113, cptr(fp), cformat("\n"))
    set_tempfree(qh, out_ptr(vertices))


def printfacet4geom_nonsimplicial(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) raises QhullFailure:
    """qh_printfacet4geom_nonsimplicial: print the ridges of a 4-d nonsimplicial facet for Geomview."""
    var dist: Float64
    set_u32(facet, FACET_visitid, u32(qh, QH_visit_id))
    if u32(qh, QH_PRINTnoplanes) or (flag(facet, FACET_visible_BIT) and u32(qh, QH_NEWfacets)):
        return
    var ridgep = first_(ptr(facet, FACET_ridges))
    while load[UInt64](ridgep):
        var ridge = load[UInt64](ridgep)
        ridgep += 8
        var neighbor = otherfacet_(ridge, facet)
        if visitid(neighbor) == u32(qh, QH_visit_id):
            continue
        if u32(qh, QH_PRINTtransparent) and not flag(neighbor, FACET_good_BIT):
            continue
        if u32(qh, QH_DOintersections):
            printhyperplaneintersection(qh, fp, facet, neighbor, ptr(ridge, RIDGE_vertices), color)
        else:
            if i32(qh, QH_DROPdim) >= 0:
                fprintf(qh, 9114, cptr(fp), cformat("OFF 3 1 1 # f%d\n"), Int32(facet_id(facet)))
            else:
                set_i32(qh, QH_printoutvar, i32(qh, QH_printoutvar) + 1)
                fprintf(qh, 9115, cptr(fp), cformat("# r%d between f%d f%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            var vertexp = first_(ptr(ridge, RIDGE_vertices))
            while load[UInt64](vertexp):
                var vertex = load[UInt64](vertexp)
                vertexp += 8
                zinc_(qh, Zdistio)
                dist = distplane_value(qh, ptr(vertex, VERTEX_point), facet)
                var point = projectpoint(qh, ptr(vertex, VERTEX_point), facet, dist)
                for k in range(Int(hull_dim(qh))):
                    if k != Int(i32(qh, QH_DROPdim)):
                        fprintf(qh, 9116, cptr(fp), cformat("%8.4g "), Float64(coord(point, k)))
                fprintf(qh, 9117, cptr(fp), cformat("\n"))
                mem_free(qh, point, i32(qh, QH_normal_size))
            if i32(qh, QH_DROPdim) >= 0:
                fprintf(qh, 9118, cptr(fp), cformat("3 0 1 2 %8.4g %8.4g %8.4g\n"), Float64(coord(color, 0)), Float64(coord(color, 1)), Float64(coord(color, 2)))


def printfacet4geom_simplicial(qh: UInt64, fp: UInt64, facet: UInt64, color: UInt64) raises QhullFailure:
    """qh_printfacet4geom_simplicial: print the ridges of a 4-d simplicial facet for Geomview."""
    set_u32(facet, FACET_visitid, u32(qh, QH_visit_id))
    if u32(qh, QH_PRINTnoplanes) or (flag(facet, FACET_visible_BIT) and u32(qh, QH_NEWfacets)):
        return
    var neighborp = first_(ptr(facet, FACET_neighbors))
    while load[UInt64](neighborp):
        var neighbor = load[UInt64](neighborp)
        neighborp += 8
        if visitid(neighbor) == u32(qh, QH_visit_id):
            continue
        if u32(qh, QH_PRINTtransparent) and not flag(neighbor, FACET_good_BIT):
            continue
        var vertices = Array[UInt64, 1](fill=set_new_delnthsorted(
            qh, ptr(facet, FACET_vertices), hull_dim(qh), set_index_(ptr(facet, FACET_neighbors), neighborp), 0))
        if u32(qh, QH_DOintersections):
            printhyperplaneintersection(qh, fp, facet, neighbor, vertices[0], color)
        else:
            if i32(qh, QH_DROPdim) >= 0:
                fprintf(qh, 9119, cptr(fp), cformat("OFF 3 1 1 # ridge between f%d f%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            else:
                set_i32(qh, QH_printoutvar, i32(qh, QH_printoutvar) + 1)
                fprintf(qh, 9120, cptr(fp), cformat("# ridge between f%d f%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            var vertexp = first_(vertices[0])
            while load[UInt64](vertexp):
                var vertex = load[UInt64](vertexp)
                vertexp += 8
                for k in range(Int(hull_dim(qh))):
                    if k != Int(i32(qh, QH_DROPdim)):
                        fprintf(qh, 9121, cptr(fp), cformat("%8.4g "), Float64(coord(ptr(vertex, VERTEX_point), k)))
                fprintf(qh, 9122, cptr(fp), cformat("\n"))
            if i32(qh, QH_DROPdim) >= 0:
                fprintf(qh, 9123, cptr(fp), cformat("3 0 1 2 %8.4g %8.4g %8.4g\n"), Float64(coord(color, 0)), Float64(coord(color, 1)), Float64(coord(color, 2)))
        set_free(qh, out_ptr(vertices))


def printfacetNvertex_nonsimplicial(qh: UInt64, fp: UInt64, facet: UInt64, id: Int32, format: Int32) raises QhullFailure:
    """qh_printfacetNvertex_nonsimplicial: print the vertices of each ridge of facet, with id."""
    if flag(facet, FACET_visible_BIT) and u32(qh, QH_NEWfacets):
        return
    var ridgep = first_(ptr(facet, FACET_ridges))
    while load[UInt64](ridgep):
        var ridge = load[UInt64](ridgep)
        ridgep += 8
        if format == PRINTtriangles:
            fprintf(qh, 9124, cptr(fp), cformat("%d "), Int32(hull_dim(qh)))
        fprintf(qh, 9125, cptr(fp), cformat("%d "), Int32(id))
        var rvertices = ptr(ridge, RIDGE_vertices)
        if bool_u32(ptr(ridge, RIDGE_top) == facet) ^ ORIENTclock:
            var vertexp = first_(rvertices)
            while load[UInt64](vertexp):
                fprintf(qh, 9126, cptr(fp), cformat("%d "), Int32(pointid(qh, ptr(load[UInt64](vertexp), VERTEX_point))))
                vertexp += 8
        else:
            for i in range(Int(set_size(qh, rvertices))):
                fprintf(qh, 9127, cptr(fp), cformat("%d "), Int32(pointid(qh, ptr(reverse12_at(rvertices, i), VERTEX_point))))
        fprintf(qh, 9128, cptr(fp), cformat("\n"))


def printfacetNvertex_simplicial(qh: UInt64, fp: UInt64, facet: UInt64, format: Int32) raises QhullFailure:
    """qh_printfacetNvertex_simplicial: print the vertices of a simplicial facet, oriented."""
    var fvertices = ptr(facet, FACET_vertices)
    if format == PRINToff or format == PRINTtriangles:
        fprintf(qh, 9129, cptr(fp), cformat("%d "), Int32(set_size(qh, fvertices)))
    if (bool_u32(flag(facet, FACET_toporient_BIT)) ^ ORIENTclock) or (
            hull_dim(qh) > 2 and not flag(facet, FACET_simplicial_BIT)):
        var vertexp = first_(fvertices)
        while load[UInt64](vertexp):
            fprintf(qh, 9130, cptr(fp), cformat("%d "), Int32(pointid(qh, ptr(load[UInt64](vertexp), VERTEX_point))))
            vertexp += 8
    else:
        for i in range(Int(set_size(qh, fvertices))):
            fprintf(qh, 9131, cptr(fp), cformat("%d "), Int32(pointid(qh, ptr(reverse12_at(fvertices, i), VERTEX_point))))
    fprintf(qh, 9132, cptr(fp), cformat("\n"))


def printfacetheader_set(qh: UInt64, fp: UInt64, facet: UInt64, set: UInt64, coplanar: Bool) raises QhullFailure:
    """The outside set or coplanar set part of qh_printfacetheader (codes 9168/9169, 9171/9172)."""
    var furthest = set_last(set)
    var size = set_size(qh, set)
    if size < 6:
        if coplanar:
            fprintf(qh, 9171, cptr(fp), cformat("    - coplanar set(furthest p%d):\n"), Int32(pointid(qh, furthest)))
        else:
            fprintf(qh, 9168, cptr(fp), cformat("    - outside set(furthest p%d):\n"), Int32(pointid(qh, furthest)))
        var pointp = first_(set)
        while load[UInt64](pointp):
            printpoint(qh, fp, cstr("     "), load[UInt64](pointp))
            pointp += 8
    elif size < 21:
        if coplanar:
            printpoints(qh, fp, cstr("    - coplanar set:"), set)
        else:
            printpoints(qh, fp, cstr("    - outside set:"), set)
    else:
        if coplanar:
            fprintf(qh, 9172, cptr(fp), cformat("    - coplanar set:  %d points."), Int32(size))
        else:
            fprintf(qh, 9169, cptr(fp), cformat("    - outside set:  %d points."), Int32(size))
        printpoint(qh, fp, cstr("  Furthest"), furthest)


def printfacetheader(qh: UInt64, fp: UInt64, facet: UInt64) raises QhullFailure:
    """qh_printfacetheader: prints header fields of a facet to fp."""
    if facet == qh_MERGEridge:
        fprintf(qh, 9133, cptr(fp), cformat(" MERGEridge\n"))
        return
    elif facet == qh_DUPLICATEridge:
        fprintf(qh, 9134, cptr(fp), cformat(" DUPLICATEridge\n"))
        return
    elif not facet:
        fprintf(qh, 9135, cptr(fp), cformat(" NULLfacet\n"))
        return
    set_u32(qh, QH_old_randomdist, u32(qh, QH_RANDOMdist))
    set_u32(qh, QH_RANDOMdist, 0)
    fprintf(qh, 9136, cptr(fp), cformat("- f%d\n"), Int32(facet_id(facet)))
    fprintf(qh, 9137, cptr(fp), cformat("    - flags:"))
    if flag(facet, FACET_toporient_BIT):
        fprintf(qh, 9138, cptr(fp), cformat(" top"))
    else:
        fprintf(qh, 9139, cptr(fp), cformat(" bottom"))
    if flag(facet, FACET_simplicial_BIT):
        fprintf(qh, 9140, cptr(fp), cformat(" simplicial"))
    if flag(facet, FACET_tricoplanar_BIT):
        fprintf(qh, 9141, cptr(fp), cformat(" tricoplanar"))
    if flag(facet, FACET_upperdelaunay_BIT):
        fprintf(qh, 9142, cptr(fp), cformat(" upperDelaunay"))
    if flag(facet, FACET_visible_BIT):
        fprintf(qh, 9143, cptr(fp), cformat(" visible"))
    if flag(facet, FACET_newfacet_BIT):
        fprintf(qh, 9144, cptr(fp), cformat(" newfacet"))
    if flag(facet, FACET_tested_BIT):
        fprintf(qh, 9145, cptr(fp), cformat(" tested"))
    if not flag(facet, FACET_good_BIT):
        fprintf(qh, 9146, cptr(fp), cformat(" notG"))
    if flag(facet, FACET_seen_BIT) and i32(qh, QH_IStracing):
        fprintf(qh, 9147, cptr(fp), cformat(" seen"))
    if flag(facet, FACET_seen2_BIT) and i32(qh, QH_IStracing):
        fprintf(qh, 9418, cptr(fp), cformat(" seen2"))
    if flag(facet, FACET_isarea_BIT):
        fprintf(qh, 9419, cptr(fp), cformat(" isarea"))
    if flag(facet, FACET_coplanarhorizon_BIT):
        fprintf(qh, 9148, cptr(fp), cformat(" coplanarhorizon"))
    if flag(facet, FACET_mergehorizon_BIT):
        fprintf(qh, 9149, cptr(fp), cformat(" mergehorizon"))
    if flag(facet, FACET_cycledone_BIT):
        fprintf(qh, 9420, cptr(fp), cformat(" cycledone"))
    if flag(facet, FACET_keepcentrum_BIT):
        fprintf(qh, 9150, cptr(fp), cformat(" keepcentrum"))
    if flag(facet, FACET_dupridge_BIT):
        fprintf(qh, 9151, cptr(fp), cformat(" dupridge"))
    if flag(facet, FACET_mergeridge_BIT) and not flag(facet, FACET_mergeridge2_BIT):
        fprintf(qh, 9152, cptr(fp), cformat(" mergeridge1"))
    if flag(facet, FACET_mergeridge2_BIT):
        fprintf(qh, 9153, cptr(fp), cformat(" mergeridge2"))
    if flag(facet, FACET_newmerge_BIT):
        fprintf(qh, 9154, cptr(fp), cformat(" newmerge"))
    if flag(facet, FACET_flipped_BIT):
        fprintf(qh, 9155, cptr(fp), cformat(" flipped"))
    if flag(facet, FACET_notfurthest_BIT):
        fprintf(qh, 9156, cptr(fp), cformat(" notfurthest"))
    if flag(facet, FACET_degenerate_BIT):
        fprintf(qh, 9157, cptr(fp), cformat(" degenerate"))
    if flag(facet, FACET_redundant_BIT):
        fprintf(qh, 9158, cptr(fp), cformat(" redundant"))
    fprintf(qh, 9159, cptr(fp), cformat("\n"))
    if flag(facet, FACET_isarea_BIT):
        fprintf(qh, 9160, cptr(fp), cformat("    - area: %2.2g\n"), Float64(f64(facet, FACET_f)))
    elif u32(qh, QH_NEWfacets) and flag(facet, FACET_visible_BIT) and ptr(facet, FACET_f):
        fprintf(qh, 9161, cptr(fp), cformat("    - replacement: f%d\n"), Int32(facet_id(ptr(facet, FACET_f))))
    elif flag(facet, FACET_newfacet_BIT):
        if ptr(facet, FACET_f) and ptr(facet, FACET_f) != facet:
            fprintf(qh, 9162, cptr(fp), cformat("    - shares same visible/horizon as f%d\n"), Int32(facet_id(ptr(facet, FACET_f))))
    elif flag(facet, FACET_tricoplanar_BIT):  # !isarea
        if ptr(facet, FACET_f):
            fprintf(qh, 9163, cptr(fp), cformat("    - owner of normal & centrum is facet f%d\n"), Int32(facet_id(ptr(facet, FACET_f))))
    elif ptr(facet, FACET_f):
        fprintf(qh, 9164, cptr(fp), cformat("    - was horizon to f%d\n"), Int32(facet_id(ptr(facet, FACET_f))))
    if nummerge(facet) == MAXnummerge:
        fprintf(qh, 9427, cptr(fp), cformat("    - merges: %dmax\n"), Int32(MAXnummerge))
    elif nummerge(facet):
        fprintf(qh, 9165, cptr(fp), cformat("    - merges: %d\n"), Int32(nummerge(facet)))
    printpointid(qh, fp, cstr("    - normal: "), hull_dim(qh), ptr(facet, FACET_normal), IDunknown)
    fprintf(qh, 9166, cptr(fp), cformat("    - offset: %10.7g\n"), Float64(f64(facet, FACET_offset)))
    if i32(qh, QH_CENTERtype) == AS_VORONOI or ptr(facet, FACET_center):
        printcenter(qh, fp, PRINTfacets, cstr("    - center: "), facet)
    if f64(facet, FACET_maxoutside) > f64(qh, QH_DISTround):  # initial value, qh_MAXoutside
        fprintf(qh, 9167, cptr(fp), cformat("    - maxoutside: %10.7g\n"), Float64(f64(facet, FACET_maxoutside)))
    var outsideset = ptr(facet, FACET_outsideset)
    if outsideset and elem(outsideset, 0):  # !SETempty_
        printfacetheader_set(qh, fp, facet, outsideset, False)
        fprintf(qh, 9170, cptr(fp), cformat("    - furthest distance= %2.2g\n"), Float64(f64(facet, FACET_furthestdist)))
    var coplanarset = ptr(facet, FACET_coplanarset)
    if coplanarset and elem(coplanarset, 0):
        printfacetheader_set(qh, fp, facet, coplanarset, True)
        var dist: Float64
        zinc_(qh, Zdistio)
        dist = distplane_value(qh, set_last(coplanarset), facet)
        fprintf(qh, 9173, cptr(fp), cformat("      furthest distance= %2.2g\n"), Float64(dist))
    printvertices(qh, fp, cstr("    - vertices:"), ptr(facet, FACET_vertices))
    fprintf(qh, 9174, cptr(fp), cformat("    - neighboring facets:"))
    var neighborp = first_(ptr(facet, FACET_neighbors))
    while load[UInt64](neighborp):
        var neighbor = load[UInt64](neighborp)
        neighborp += 8
        if neighbor == qh_MERGEridge:
            fprintf(qh, 9175, cptr(fp), cformat(" MERGEridge"))
        elif neighbor == qh_DUPLICATEridge:
            fprintf(qh, 9176, cptr(fp), cformat(" DUPLICATEridge"))
        else:
            fprintf(qh, 9177, cptr(fp), cformat(" f%d"), Int32(facet_id(neighbor)))
    fprintf(qh, 9178, cptr(fp), cformat("\n"))
    set_u32(qh, QH_RANDOMdist, u32(qh, QH_old_randomdist))


def printfacetridges(qh: UInt64, fp: UInt64, facet: UInt64) raises QhullFailure:
    """qh_printfacetridges: prints ridges of a facet to fp."""
    var numridges: Int32 = 0
    var ridges = ptr(facet, FACET_ridges)
    if flag(facet, FACET_visible_BIT) and u32(qh, QH_NEWfacets):
        fprintf(qh, 9179, cptr(fp), cformat("    - ridges (tentative ids):"))
        var ridgep = first_(ridges)
        while load[UInt64](ridgep):
            fprintf(qh, 9180, cptr(fp), cformat(" r%d"), Int32(ridge_id(load[UInt64](ridgep))))
            ridgep += 8
        fprintf(qh, 9181, cptr(fp), cformat("\n"))
    else:
        fprintf(qh, 9182, cptr(fp), cformat("    - ridges:\n"))
        var ridgep = first_(ridges)
        while load[UInt64](ridgep):
            set_flag(load[UInt64](ridgep), RIDGE_seen_BIT, False)
            ridgep += 8
        if hull_dim(qh) == 3:
            var ridge = elem(ridges, 0)
            while ridge and not flag(ridge, RIDGE_seen_BIT):
                set_flag(ridge, RIDGE_seen_BIT, True)
                printridge(qh, fp, ridge)
                numridges += 1
                ridge = nextridge3d(ridge, facet, out_at[UInt64](0))
        else:
            var neighborp = first_(ptr(facet, FACET_neighbors))
            while load[UInt64](neighborp):
                var neighbor = load[UInt64](neighborp)
                neighborp += 8
                ridgep = first_(ridges)
                while load[UInt64](ridgep):
                    var ridge = load[UInt64](ridgep)
                    ridgep += 8
                    if otherfacet_(ridge, facet) == neighbor and not flag(ridge, RIDGE_seen_BIT):
                        set_flag(ridge, RIDGE_seen_BIT, True)
                        printridge(qh, fp, ridge)
                        numridges += 1
        var n = set_size(qh, ridges)
        if n == 1 and flag(facet, FACET_newfacet_BIT) and u32(qh, QH_NEWtentative):
            fprintf(qh, 9411, cptr(fp), cformat("     - horizon ridge to visible facet\n"))
        if numridges != n:
            fprintf(qh, 9183, cptr(fp), cformat("     - all ridges:"))
            ridgep = first_(ridges)
            while load[UInt64](ridgep):
                fprintf(qh, 9184, cptr(fp), cformat(" r%d"), Int32(ridge_id(load[UInt64](ridgep))))
                ridgep += 8
            fprintf(qh, 9185, cptr(fp), cformat("\n"))
        # non-3d ridges w/o non-simplicial neighbors
        ridgep = first_(ridges)
        while load[UInt64](ridgep):
            var ridge = load[UInt64](ridgep)
            ridgep += 8
            if not flag(ridge, RIDGE_seen_BIT):
                printridge(qh, fp, ridge)


def printfacets(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printfacets: prints facetlist and/or facet set in output format."""
    set_u32(qh, QH_old_randomdist, u32(qh, QH_RANDOMdist))
    set_u32(qh, QH_RANDOMdist, 0)
    if u32(qh, QH_CDDoutput) and (format == PRINTcentrums or format == PRINTpointintersect or format == PRINToff):
        fprintf(qh, 7056, cptr(ferr(qh)), cformat("qhull warning: CDD format is not available for centrums, halfspace\nintersections, and OFF file format.\n"))
    if format == PRINTnone:
        pass  # print nothing
    elif format == PRINTaverage:
        var vertices = Array[UInt64, 1](fill=facetvertices(qh, facetlist, facets, printall))
        var center = getcenter(qh, vertices[0])
        fprintf(qh, 9186, cptr(fp), cformat("%d 1\n"), Int32(hull_dim(qh)))
        printpointid(qh, fp, 0, hull_dim(qh), center, IDunknown)
        mem_free(qh, center, i32(qh, QH_normal_size))
        set_tempfree(qh, out_ptr(vertices))
    elif format == PRINTextremes:
        if u32(qh, QH_DELAUNAY):
            printextremes_d(qh, fp, facetlist, facets, printall)
        elif hull_dim(qh) == 2:
            printextremes_2d(qh, fp, facetlist, facets, printall)
        else:
            printextremes(qh, fp, facetlist, facets, printall)
    elif format == PRINToptions:
        fprintf(qh, 9187, cptr(fp), cformat("Options selected for Qhull %s:\n%s\n"), cformat(VERSION), cptr(qh + UInt64(QH_qhull_options)))
    elif format == PRINTpoints and not u32(qh, QH_VORONOI):
        printpoints_out(qh, fp, facetlist, facets, printall)
    elif format == PRINTqhull:
        var cmds = commands(qh)
        fprintf(qh, 9188, cptr(fp), cformat("%s | %s\n"), cptr(cmds[0]), cptr(cmds[1]))
    elif format == PRINTsize:
        fprintf(qh, 9189, cptr(fp), cformat("0\n2 "))
        real_1(qh, fp, 9190, f64(qh, QH_totarea))
        real_1(qh, fp, 9191, f64(qh, QH_totvol))
        fprintf(qh, 9192, cptr(fp), cformat("\n"))
    elif format == PRINTsummary:
        var numfacets = Array[Int32, 1](fill=0)
        var numsimplicial = Array[Int32, 1](fill=0)
        var totneighbors = Array[Int32, 1](fill=0)
        var numridges = Array[Int32, 1](fill=0)
        var numcoplanars = Array[Int32, 1](fill=0)
        var numtricoplanars = Array[Int32, 1](fill=0)
        countfacets(qh, facetlist, facets, printall, out_ptr(numfacets), out_ptr(numsimplicial),
                    out_ptr(totneighbors), out_ptr(numridges), out_ptr(numcoplanars), out_ptr(numtricoplanars))
        var vertices = Array[UInt64, 1](fill=facetvertices(qh, facetlist, facets, printall))
        fprintf(qh, 9193, cptr(fp), cformat("10 %d %d %d %d %d %d %d %d %d %d\n2 "), Int32(hull_dim(qh)), Int32(i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points))), Int32(i32(qh, QH_num_vertices)), Int32(i32(qh, QH_num_facets) - i32(qh, QH_num_visible)), Int32(set_size(qh, vertices[0])), Int32(numfacets[0]), Int32(numcoplanars[0]), Int32(numfacets[0] - numsimplicial[0]), Int32(zval_(qh, Zdelvertextot)), Int32(numtricoplanars[0]))
        set_tempfree(qh, out_ptr(vertices))
        var outerplane = Array[Float64, 1](fill=0)
        var innerplane = Array[Float64, 1](fill=0)
        outerinner(qh, 0, out_ptr(outerplane), out_ptr(innerplane))
        fprintf(qh, 9194, cptr(fp), cformat("%6.16g %6.16g\n"), Float64(outerplane[0]), Float64(innerplane[0]))
    elif format == PRINTvneighbors:
        printvneighbors(qh, fp, facetlist, facets, printall)
    elif u32(qh, QH_VORONOI) and format == PRINToff:
        printvoronoi(qh, fp, format, facetlist, facets, printall)
    elif u32(qh, QH_VORONOI) and format == PRINTgeom:
        printbegin(qh, fp, format, facetlist, facets, printall)
        printvoronoi(qh, fp, format, facetlist, facets, printall)
        printend(qh, fp, format, facetlist, facets, printall)
    elif u32(qh, QH_VORONOI) and (format == PRINTvertices or format == PRINTinner or format == PRINTouter):
        printvdiagram(qh, fp, format, facetlist, facets, printall)
    else:
        printbegin(qh, fp, format, facetlist, facets, printall)
        var facet = facetlist
        while facet and ptr(facet, FACET_next):
            printafacet(qh, fp, format, facet, printall)
            facet = ptr(facet, FACET_next)
        if facets:
            var facetp = first_(facets)
            while load[UInt64](facetp):
                printafacet(qh, fp, format, load[UInt64](facetp), printall)
                facetp += 8
        printend(qh, fp, format, facetlist, facets, printall)
    set_u32(qh, QH_RANDOMdist, u32(qh, QH_old_randomdist))


def printhyperplaneintersection(qh: UInt64, fp: UInt64, facet1: UInt64, facet2: UInt64, vertices: UInt64,
                                color: UInt64) raises QhullFailure:
    """qh_printhyperplaneintersection: print Geomview OFF or 4OFF for the intersection of two hyperplanes."""
    var buf = Array[Float64, 4](fill=0.0)
    printhyperplaneintersection_impl(qh, fp, facet1, facet2, vertices, color, out_ptr(buf))


@inline(.never)
def printhyperplaneintersection_impl(qh: UInt64, fp: UInt64, facet1: UInt64, facet2: UInt64,
                                     vertices: UInt64, color: UInt64, buf: RealOut) raises QhullFailure:
    var dist1: Float64 = 0
    var dist2: Float64 = 0
    var nearzero1 = Array[UInt32, 1](fill=0)
    var nearzero2 = Array[UInt32, 1](fill=0)
    var p = out_addr(buf)
    var costheta = getangle(qh, ptr(facet1, FACET_normal), ptr(facet2, FACET_normal))
    var denominator = 1 - costheta * costheta
    var i = set_size(qh, vertices)
    if hull_dim(qh) == 3:
        fprintf(qh, 9195, cptr(fp), cformat("VECT 1 %d 1 %d 1 "), Int32(i), Int32(i))
    elif hull_dim(qh) == 4 and i32(qh, QH_DROPdim) >= 0:
        fprintf(qh, 9196, cptr(fp), cformat("OFF 3 1 1 "))
    else:
        set_i32(qh, QH_printoutvar, i32(qh, QH_printoutvar) + 1)
    fprintf(qh, 9197, cptr(fp), cformat("# intersect f%d f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var mindenom = 1 / (10.0 * f64(qh, QH_MAXabs_coord))
    var vertexp = first_(vertices)
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        zadd_(qh, Zdistio, 2)
        dist1 = distplane_value(qh, ptr(vertex, VERTEX_point), facet1)
        dist2 = distplane_value(qh, ptr(vertex, VERTEX_point), facet2)
        var s = divzero(-dist1 + costheta * dist2, denominator, mindenom, out_ptr(nearzero1))
        var t = divzero(-dist2 + costheta * dist1, denominator, mindenom, out_ptr(nearzero2))
        if nearzero1[0] or nearzero2[0]:
            s = 0.0
            t = 0.0
        var k = Int(hull_dim(qh))
        while k > 0:
            k -= 1
            set_coord(p, k, coord(ptr(vertex, VERTEX_point), k) + coord(ptr(facet1, FACET_normal), k) * s
                      + coord(ptr(facet2, FACET_normal), k) * t)
        if i32(qh, QH_PRINTdim) <= 3:
            projectdim3(qh, p, p)
            fprintf(qh, 9198, cptr(fp), cformat("%8.4g %8.4g %8.4g # "), Float64(coord(p, 0)), Float64(coord(p, 1)), Float64(coord(p, 2)))
        else:
            fprintf(qh, 9199, cptr(fp), cformat("%8.4g %8.4g %8.4g %8.4g # "), Float64(coord(p, 0)), Float64(coord(p, 1)), Float64(coord(p, 2)), Float64(coord(p, 3)))
        if nearzero1[0] + nearzero2[0]:
            fprintf(qh, 9200, cptr(fp), cformat("p%d(coplanar facets)\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))))
        else:
            fprintf(qh, 9201, cptr(fp), cformat("projected p%d\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))))
    if hull_dim(qh) == 3:
        fprintf(qh, 9202, cptr(fp), cformat("%8.4g %8.4g %8.4g 1.0\n"), Float64(coord(color, 0)), Float64(coord(color, 1)), Float64(coord(color, 2)))
    elif hull_dim(qh) == 4 and i32(qh, QH_DROPdim) >= 0:
        fprintf(qh, 9203, cptr(fp), cformat("3 0 1 2 %8.4g %8.4g %8.4g 1.0\n"), Float64(coord(color, 0)), Float64(coord(color, 1)), Float64(coord(color, 2)))


def printline3geom(qh: UInt64, fp: UInt64, pointA: UInt64, pointB: UInt64, color: UInt64) raises QhullFailure:
    """qh_printline3geom: prints a line as a VECT, projected to 3-d."""
    var buf = Array[Float64, 8](fill=0.0)  # pA[4], pB[4]
    printline3geom_impl(qh, fp, pointA, pointB, color, out_ptr(buf))


@inline(.never)
def printline3geom_impl(qh: UInt64, fp: UInt64, pointA: UInt64, pointB: UInt64, color: UInt64, buf: RealOut) raises QhullFailure:
    var pA = out_addr(buf)
    var pB = pA + 32
    projectdim3(qh, pointA, pA)
    projectdim3(qh, pointB, pB)
    if (fabs_(coord(pA, 0) - coord(pB, 0)) > 1e-3) or (fabs_(coord(pA, 1) - coord(pB, 1)) > 1e-3) or (
            fabs_(coord(pA, 2) - coord(pB, 2)) > 1e-3):
        fprintf(qh, 9204, cptr(fp), cformat("VECT 1 2 1 2 1\n"))
        for k in range(3):
            fprintf(qh, 9205, cptr(fp), cformat("%8.4g "), Float64(coord(pB, k)))
        fprintf(qh, 9206, cptr(fp), cformat(" # p%d\n"), Int32(pointid(qh, pointB)))
    else:
        fprintf(qh, 9207, cptr(fp), cformat("VECT 1 1 1 1 1\n"))
    for k in range(3):
        fprintf(qh, 9208, cptr(fp), cformat("%8.4g "), Float64(coord(pA, k)))
    fprintf(qh, 9209, cptr(fp), cformat(" # p%d\n"), Int32(pointid(qh, pointA)))
    fprintf(qh, 9210, cptr(fp), cformat("%8.4g %8.4g %8.4g 1\n"), Float64(coord(color, 0)), Float64(coord(color, 1)), Float64(coord(color, 2)))


def printneighborhood(qh: UInt64, fp: UInt64, format: Int32, facetA: UInt64, facetB_in: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printneighborhood: print neighborhood of one or two facets."""
    var facetB = facetB_in
    if format == PRINTnone:
        return
    findgood_all(qh, ptr(qh, QH_facet_list))
    if facetA == facetB:
        facetB = 0
    var facets = Array[UInt64, 1](fill=set_temp(qh, 2 * (set_size(qh, ptr(facetA, FACET_neighbors)) + 1)))
    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
    var facet = facetA
    while facet:
        if visitid(facet) != u32(qh, QH_visit_id):
            set_u32(facet, FACET_visitid, u32(qh, QH_visit_id))
            set_append(qh, out_ptr(facets), facet)
        var neighborp = first_(ptr(facet, FACET_neighbors))
        while load[UInt64](neighborp):
            var neighbor = load[UInt64](neighborp)
            neighborp += 8
            if visitid(neighbor) == u32(qh, QH_visit_id):
                continue
            set_u32(neighbor, FACET_visitid, u32(qh, QH_visit_id))
            if printall or not skipfacet(qh, neighbor):
                set_append(qh, out_ptr(facets), neighbor)
        facet = facetB if facet == facetA else 0
    printfacets(qh, fp, format, 0, facets[0], printall)
    set_tempfree(qh, out_ptr(facets))


def printpoint(qh: UInt64, fp: UInt64, string: UInt64, point: UInt64) raises QhullFailure:
    """qh_printpoint: prints the coordinates of a point."""
    var id = Int32(pointid(qh, point))
    printpointid(qh, fp, string, hull_dim(qh), point, id)


def printpointid(qh: UInt64, fp: UInt64, string: UInt64, dim: Int32, point: UInt64, id: Int32) raises QhullFailure:
    """qh_printpointid: prints the coordinates of a point, with its id if string."""
    if not point:
        return
    if string:
        fprintf(qh, 9211, cptr(fp), cformat("%s"), cptr(string))
        if id != IDunknown and id != -3:  # qh_IDnone
            fprintf(qh, 9212, cptr(fp), cformat(" p%d: "), Int32(id))
    var p = point
    for _ in range(Int(dim)):
        var r = coordp(p)
        p += 8
        if string:
            fprintf(qh, 9213, cptr(fp), cformat(" %8.4g"), Float64(r))
        else:
            real_1(qh, fp, 9214, r)
    fprintf(qh, 9215, cptr(fp), cformat("\n"))


def printpoint3(qh: UInt64, fp: UInt64, point: UInt64) raises QhullFailure:
    """qh_printpoint3: prints 2-d, 3-d, or 4-d point as Geomview 3-d coordinates."""
    var buf = Array[Float64, 4](fill=0.0)
    printpoint3_impl(qh, fp, point, out_ptr(buf))


@inline(.never)
def printpoint3_impl(qh: UInt64, fp: UInt64, point: UInt64, buf: RealOut) raises QhullFailure:
    var p = out_addr(buf)
    projectdim3(qh, point, p)
    for k in range(3):
        fprintf(qh, 9216, cptr(fp), cformat("%8.4g "), Float64(coord(p, k)))
    fprintf(qh, 9217, cptr(fp), cformat(" # p%d\n"), Int32(pointid(qh, point)))


def printpoints_out_coplanar(qh: UInt64, facet: UInt64, points: UInt64, printall: UInt32):
    """The coplanar points of a facet for qh_printpoints_out."""
    if not printall and skipfacet(qh, facet):
        return
    var coplanarset = ptr(facet, FACET_coplanarset)
    if not coplanarset:
        return
    var pointp = first_(coplanarset)
    while load[UInt64](pointp):
        var point = load[UInt64](pointp)
        pointp += 8
        var id = Int32(pointid(qh, point))
        if id >= 0:
            store[UInt64](elem_addr(points, id), point)


def printpoints_out(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printpoints_out: prints vertices, coplanar/inside points, for facets by their point coordinates."""
    var allpoints = i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points))
    var numpoints: Int32 = 0
    var points = Array[UInt64, 1](fill=set_temp(qh, allpoints))
    set_zero(qh, points[0], 0, allpoints)
    var vertices = Array[UInt64, 1](fill=facetvertices(qh, facetlist, facets, printall))
    var vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        var id = Int32(pointid(qh, ptr(vertex, VERTEX_point)))
        if id >= 0:
            store[UInt64](elem_addr(points[0], id), ptr(vertex, VERTEX_point))
    if u32(qh, QH_KEEPinside) or u32(qh, QH_KEEPcoplanar) or u32(qh, QH_KEEPnearinside):
        var facet = facetlist
        while facet and ptr(facet, FACET_next):
            printpoints_out_coplanar(qh, facet, points[0], printall)
            facet = ptr(facet, FACET_next)
        if facets:
            var facetp = first_(facets)
            while load[UInt64](facetp):
                printpoints_out_coplanar(qh, load[UInt64](facetp), points[0], printall)
                facetp += 8
    set_tempfree(qh, out_ptr(vertices))
    var point_n = set_size(qh, points[0])
    for point_i in range(Int(point_n)):
        if elem(points[0], Int32(point_i)):
            numpoints += 1
    if u32(qh, QH_CDDoutput):
        var cmds = commands(qh)
        fprintf(qh, 9218, cptr(fp), cformat("%s | %s\nbegin\n%d %d real\n"), cptr(cmds[0]), cptr(cmds[1]), Int32(numpoints), Int32(hull_dim(qh) + 1))
    else:
        fprintf(qh, 9219, cptr(fp), cformat("%d\n%d\n"), Int32(hull_dim(qh)), Int32(numpoints))
    for point_i in range(Int(point_n)):
        var point = elem(points[0], Int32(point_i))
        if point:
            if u32(qh, QH_CDDoutput):
                fprintf(qh, 9220, cptr(fp), cformat("1 "))
            printpoint(qh, fp, 0, point)
    if u32(qh, QH_CDDoutput):
        fprintf(qh, 9221, cptr(fp), cformat("end\n"))
    set_tempfree(qh, out_ptr(points))


def printpointvect(qh: UInt64, fp: UInt64, point: UInt64, normal: UInt64, center: UInt64, radius: Float64,
                   color: UInt64) raises QhullFailure:
    """qh_printpointvect: prints a 2-d, 3-d, or 4-d point as 3-d VECT's relative to normal or to center point."""
    var buf = Array[Float64, 8](fill=0.0)  # diff[4], pointA[4]
    printpointvect_impl(qh, fp, point, normal, center, radius, color, out_ptr(buf))


@inline(.never)
def printpointvect_impl(qh: UInt64, fp: UInt64, point: UInt64, normal: UInt64, center: UInt64,
                        radius: Float64, color: UInt64, buf: RealOut) raises QhullFailure:
    var diff = out_addr(buf)
    var pointA = diff + 32
    var k = Int(hull_dim(qh))
    while k > 0:
        k -= 1
        if center:
            set_coord(diff, k, coord(point, k) - coord(center, k))
        elif normal:
            set_coord(diff, k, coord(normal, k))
        else:
            set_coord(diff, k, 0.0)
    if center:
        normalize2(qh, diff, hull_dim(qh), 1, 0, 0)
    k = Int(hull_dim(qh))
    while k > 0:
        k -= 1
        set_coord(pointA, k, coord(point, k) + coord(diff, k) * radius)
    printline3geom(qh, fp, point, pointA, color)


def printpointvect2(qh: UInt64, fp: UInt64, point: UInt64, normal: UInt64, center: UInt64, radius: Float64) raises QhullFailure:
    """qh_printpointvect2: prints a 2-d, 3-d, or 4-d point as 2 3-d VECT's for an imprecise point."""
    var buf = Array[Float64, 6](fill=1.0)  # red[3], yellow[3]
    buf[1] = 0.0
    buf[2] = 0.0
    buf[5] = 0.0
    printpointvect2_impl(qh, fp, point, normal, center, radius, out_ptr(buf))


@inline(.never)
def printpointvect2_impl(qh: UInt64, fp: UInt64, point: UInt64, normal: UInt64, center: UInt64,
                         radius: Float64, buf: RealOut) raises QhullFailure:
    var red = out_addr(buf)
    printpointvect(qh, fp, point, normal, center, radius, red)
    printpointvect(qh, fp, point, normal, center, -radius, red + 24)


def printridge(qh: UInt64, fp: UInt64, ridge: UInt64) raises QhullFailure:
    """qh_printridge: prints the information in a ridge."""
    fprintf(qh, 9222, cptr(fp), cformat("     - r%d"), Int32(ridge_id(ridge)))
    if flag(ridge, RIDGE_tested_BIT):
        fprintf(qh, 9223, cptr(fp), cformat(" tested"))
    if flag(ridge, RIDGE_nonconvex_BIT):
        fprintf(qh, 9224, cptr(fp), cformat(" nonconvex"))
    if flag(ridge, RIDGE_mergevertex_BIT):
        fprintf(qh, 9421, cptr(fp), cformat(" mergevertex"))
    if flag(ridge, RIDGE_mergevertex2_BIT):
        fprintf(qh, 9422, cptr(fp), cformat(" mergevertex2"))
    if flag(ridge, RIDGE_simplicialtop_BIT):
        fprintf(qh, 9425, cptr(fp), cformat(" simplicialtop"))
    if flag(ridge, RIDGE_simplicialbot_BIT):
        fprintf(qh, 9423, cptr(fp), cformat(" simplicialbot"))
    fprintf(qh, 9225, cptr(fp), cformat("\n"))
    printvertices(qh, fp, cstr("           vertices:"), ptr(ridge, RIDGE_vertices))
    if ptr(ridge, RIDGE_top) and ptr(ridge, RIDGE_bottom):
        fprintf(qh, 9226, cptr(fp), cformat("           between f%d and f%d\n"), Int32(facet_id(ptr(ridge, RIDGE_top))), Int32(facet_id(ptr(ridge, RIDGE_bottom))))


def printspheres(qh: UInt64, fp: UInt64, vertices: UInt64, radius: Float64) raises QhullFailure:
    """qh_printspheres: prints 3-d vertices as OFF spheres."""
    set_i32(qh, QH_printoutnum, i32(qh, QH_printoutnum) + 1)
    fprintf(qh, 9227, cptr(fp), cformat("""{appearance {-edge -normal normscale 0} {
INST geom {define vsphere OFF
18 32 48

0 0 1
1 0 0
0 1 0
-1 0 0
0 -1 0
0 0 -1
0.707107 0 0.707107
0 -0.707107 0.707107
0.707107 -0.707107 0
-0.707107 0 0.707107
-0.707107 -0.707107 0
0 0.707107 0.707107
-0.707107 0.707107 0
0.707107 0.707107 0
0.707107 0 -0.707107
0 0.707107 -0.707107
-0.707107 0 -0.707107
0 -0.707107 -0.707107

3 0 6 11
3 0 7 6 
3 0 9 7 
3 0 11 9
3 1 6 8 
3 1 8 14
3 1 13 6
3 1 14 13
3 2 11 13
3 2 12 11
3 2 13 15
3 2 15 12
3 3 9 12
3 3 10 9
3 3 12 16
3 3 16 10
3 4 7 10
3 4 8 7
3 4 10 17
3 4 17 8
3 5 14 17
3 5 15 14
3 5 16 15
3 5 17 16
3 6 13 11
3 7 8 6
3 9 10 7
3 11 12 9
3 14 8 17
3 15 13 14
3 16 12 15
3 17 10 16
} transforms { TLIST
"""))
    var vertexp = first_(vertices)
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        fprintf(qh, 9228, cptr(fp), cformat("%8.4g 0 0 0 # v%d\n 0 %8.4g 0 0\n0 0 %8.4g 0\n"), Float64(radius), Int32(vertex_id(vertex)), Float64(radius), Float64(radius))
        printpoint3(qh, fp, ptr(vertex, VERTEX_point))
        fprintf(qh, 9229, cptr(fp), cformat("1\n"))
    fprintf(qh, 9230, cptr(fp), cformat("}}}\n"))


def printvdiagram(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printvdiagram: print Voronoi diagram for 'o', 'Fi', 'Fo'."""
    var innerouter = RIDGEall
    var printvridge = VoronoiCallback(0, 0)
    if format == PRINTvertices:
        innerouter = RIDGEall
        printvridge = VoronoiCallback(RIDGE_CALLBACK, 0)
    elif format == PRINTinner:
        innerouter = RIDGEinner
        printvridge = VoronoiCallback(NORMAL_CALLBACK, 0)
    elif format == PRINTouter:
        innerouter = RIDGEouter
        printvridge = VoronoiCallback(NORMAL_CALLBACK, 0)
    else:
        fprintf(qh, 6219, cptr(ferr(qh)), cformat("qhull internal error (qh_printvdiagram): unknown print format %d.\n"), Int32(format))
        errexit(qh, qh_ERRqhull)
    var isLower = Array[UInt32, 1](fill=0)
    var numcenters = Array[Int32, 1](fill=0)
    var vertices = Array[UInt64, 1](fill=markvoronoi(qh, facetlist, facets, printall, out_ptr(isLower),
                                                       out_ptr(numcenters)))
    var totcount = printvdiagram2(qh, 0, VoronoiCallback(0, 0), vertices[0], innerouter, 0)
    fprintf(qh, 9231, cptr(fp), cformat("%d\n"), Int32(totcount))
    totcount = printvdiagram2(qh, fp, printvridge, vertices[0], innerouter, 1)  # inorder
    set_tempfree(qh, out_ptr(vertices))


def printvdiagram2(qh: UInt64, fp: UInt64, printvridge: VoronoiCallback, vertices: UInt64, innerouter: Int32,
                   inorder: UInt32) raises QhullFailure -> Int32:
    """qh_printvdiagram2: visit all pairs of input sites (vertices) for selected Voronoi vertices."""
    var totcount: Int32 = 0
    var vertex = ptr(qh, QH_vertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        set_flag(vertex, VERTEX_seen_BIT, False)
        vertex = ptr(vertex, VERTEX_next)
    var vertex_n = set_size(qh, vertices)
    for vertex_i in range(Int(vertex_n)):
        vertex = elem(vertices, Int32(vertex_i))
        if vertex:
            if i32(qh, QH_GOODvertex) > 0 and Int32(pointid(qh, ptr(vertex, VERTEX_point))) + 1 != i32(qh, QH_GOODvertex):
                continue
            totcount += eachvoronoi(qh, fp, printvridge, vertex, 0, innerouter, inorder)  # !qh_ALL
    return totcount


def printvertex(qh: UInt64, fp: UInt64, vertex: UInt64) raises QhullFailure:
    """qh_printvertex: prints the information in a vertex."""
    var count = 0
    if not vertex:
        fprintf(qh, 9234, cptr(fp), cformat("  NULLvertex\n"))
        return
    fprintf(qh, 9235, cptr(fp), cformat("- p%d(v%d):"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)))
    var point = ptr(vertex, VERTEX_point)
    if point:
        for _ in range(Int(hull_dim(qh))):
            var r = coordp(point)
            point += 8
            fprintf(qh, 9236, cptr(fp), cformat(" %5.2g"), Float64(r))
    if flag(vertex, VERTEX_deleted_BIT):
        fprintf(qh, 9237, cptr(fp), cformat(" deleted"))
    if flag(vertex, VERTEX_delridge_BIT):
        fprintf(qh, 9238, cptr(fp), cformat(" delridge"))
    if flag(vertex, VERTEX_newfacet_BIT):
        fprintf(qh, 9415, cptr(fp), cformat(" newfacet"))
    if flag(vertex, VERTEX_seen_BIT) and i32(qh, QH_IStracing):
        fprintf(qh, 9416, cptr(fp), cformat(" seen"))
    if flag(vertex, VERTEX_seen2_BIT) and i32(qh, QH_IStracing):
        fprintf(qh, 9417, cptr(fp), cformat(" seen2"))
    fprintf(qh, 9239, cptr(fp), cformat("\n"))
    if ptr(vertex, VERTEX_neighbors):
        fprintf(qh, 9240, cptr(fp), cformat("  neighbors:"))
        var neighborp = first_(ptr(vertex, VERTEX_neighbors))
        while load[UInt64](neighborp):
            var neighbor = load[UInt64](neighborp)
            neighborp += 8
            count += 1
            if count % 100 == 0:
                fprintf(qh, 9241, cptr(fp), cformat("\n     "))
            fprintf(qh, 9242, cptr(fp), cformat(" f%d"), Int32(facet_id(neighbor)))
        fprintf(qh, 9243, cptr(fp), cformat("\n"))


def printvertexlist(qh: UInt64, fp: UInt64, string: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printvertexlist: print vertices used by a list or set of facets."""
    var vertices = Array[UInt64, 1](fill=facetvertices(qh, facetlist, facets, printall))
    fprintf(qh, 9244, cptr(fp), cformat("%s"), cptr(string))
    var vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        printvertex(qh, fp, load[UInt64](vertexp))
        vertexp += 8
    set_tempfree(qh, out_ptr(vertices))


def printvertices(qh: UInt64, fp: UInt64, string: UInt64, vertices: UInt64) raises QhullFailure:
    """qh_printvertices: prints vertices in a set."""
    fprintf(qh, 9245, cptr(fp), cformat("%s"), cptr(string))
    var vertexp = first_(vertices)
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        fprintf(qh, 9246, cptr(fp), cformat(" p%d(v%d)"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)))
    fprintf(qh, 9247, cptr(fp), cformat("\n"))


def vneighbor_id(facet: UInt64) -> Int64:
    """neighbor->visitid ? neighbor->visitid - 1 : 0 - neighbor->id (unsigned arithmetic, printed with %d)."""
    if visitid(facet):
        return Int64(Int32(bitcast_i32(visitid(facet) - 1)))
    return Int64(Int32(bitcast_i32(UInt32(0) - u32(facet, FACET_id))))


@inline(.always)
def bitcast_i32(value: UInt32) -> Int32:
    return Int32(Int64(value) - (Int64(1) << 32) if value >= UInt32(1) << 31 else Int64(value))


def printvneighbors_coplanar(qh: UInt64, facet: UInt64, coplanar_points: UInt64) raises QhullFailure:
    var coplanarset = ptr(facet, FACET_coplanarset)
    if not coplanarset:
        return
    var pointp = first_(coplanarset)
    while load[UInt64](pointp):
        point_add(qh, coplanar_points, load[UInt64](pointp), facet)
        pointp += 8


def printvneighbors(qh: UInt64, fp: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printvneighbors: print vertex neighbors of vertices in facetlist and facets ('FN')."""
    var numpoints = i32(qh, QH_num_points) + set_size(qh, ptr(qh, QH_other_points))
    var numfacets = Array[Int32, 1](fill=0)
    var numsimplicial = Array[Int32, 1](fill=0)
    var totneighbors = Array[Int32, 1](fill=0)
    var numridges = Array[Int32, 1](fill=0)
    var numcoplanars = Array[Int32, 1](fill=0)
    var numtricoplanars = Array[Int32, 1](fill=0)
    countfacets(qh, facetlist, facets, printall, out_ptr(numfacets), out_ptr(numsimplicial), out_ptr(totneighbors),
                out_ptr(numridges), out_ptr(numcoplanars), out_ptr(numtricoplanars))  # sets facet->visitid
    fprintf(qh, 9248, cptr(fp), cformat("%d\n"), Int32(numpoints))
    vertexneighbors(qh)
    var vertices = Array[UInt64, 1](fill=facetvertices(qh, facetlist, facets, printall))
    var vertex_points = Array[UInt64, 1](fill=set_temp(qh, numpoints))
    var coplanar_points = Array[UInt64, 1](fill=set_temp(qh, numpoints))
    set_zero(qh, vertex_points[0], 0, numpoints)
    set_zero(qh, coplanar_points[0], 0, numpoints)
    var vertexp = first_(vertices[0])
    while load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        point_add(qh, vertex_points[0], ptr(vertex, VERTEX_point), vertex)
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        printvneighbors_coplanar(qh, facet, coplanar_points[0])
        facet = ptr(facet, FACET_next)
    if facets:
        var facetp = first_(facets)
        while load[UInt64](facetp):
            printvneighbors_coplanar(qh, load[UInt64](facetp), coplanar_points[0])
            facetp += 8
    var vertex_n = set_size(qh, vertex_points[0])
    for vertex_i in range(Int(vertex_n)):
        var vertex = elem(vertex_points[0], Int32(vertex_i))
        if vertex:
            var numneighbors = set_size(qh, ptr(vertex, VERTEX_neighbors))
            fprintf(qh, 9249, cptr(fp), cformat("%d"), Int32(numneighbors))
            order_vertexneighbors(qh, vertex)
            var neighborp = first_(ptr(vertex, VERTEX_neighbors))
            while load[UInt64](neighborp):
                fprintf(qh, 9250, cptr(fp), cformat(" %d"), Int32(vneighbor_id(load[UInt64](neighborp))))
                neighborp += 8
            fprintf(qh, 9251, cptr(fp), cformat("\n"))
        else:
            var cfacet = elem(coplanar_points[0], Int32(vertex_i))
            if cfacet:
                fprintf(qh, 9252, cptr(fp), cformat("1 %d\n"), Int32(vneighbor_id(cfacet)))
            else:
                fprintf(qh, 9253, cptr(fp), cformat("0\n"))
    set_tempfree(qh, out_ptr(coplanar_points))
    set_tempfree(qh, out_ptr(vertex_points))
    set_tempfree(qh, out_ptr(vertices))


def printvoronoi_center(qh: UInt64, fp: UInt64, format: Int32, facet: UInt64, numfacets: UInt32, mut vid: Int32) raises QhullFailure:
    """The Voronoi center of one facet in qh_printvoronoi (codes 9260/9261 are equal)."""
    if visitid(facet) and visitid(facet) < numfacets:
        if format == PRINTgeom:
            fprintf(qh, 9260, cptr(fp), cformat("# %d f%d\n"), Int32(vid), Int32(facet_id(facet)))
            vid += 1
        printcenter(qh, fp, format, 0, facet)


def printvoronoi(qh: UInt64, fp: UInt64, format: Int32, facetlist: UInt64, facets: UInt64, printall: UInt32) raises QhullFailure:
    """qh_printvoronoi: print Voronoi diagram in 'o' or 'G' format."""
    var numvertices: Int32 = 0
    var vid: Int32 = 1
    var numfacets = UInt32(i32(qh, QH_num_facets))
    var isLower = Array[UInt32, 1](fill=0)
    var numcenters = Array[Int32, 1](fill=0)
    var vertices = Array[UInt64, 1](fill=markvoronoi(qh, facetlist, facets, printall, out_ptr(isLower),
                                                       out_ptr(numcenters)))
    var vertex_n = set_size(qh, vertices[0])
    for vertex_i in range(Int(vertex_n)):
        var vertex = elem(vertices[0], Int32(vertex_i))
        if vertex:
            numvertices += 1
            var numneighbors = 0
            var numinf = 0
            var neighborp = first_(ptr(vertex, VERTEX_neighbors))
            while load[UInt64](neighborp):
                var neighbor = load[UInt64](neighborp)
                neighborp += 8
                if visitid(neighbor) == 0:
                    numinf = 1
                elif visitid(neighbor) < numfacets:
                    numneighbors += 1
            if numinf and not numneighbors:
                store[UInt64](elem_addr(vertices[0], Int32(vertex_i)), 0)
                numvertices -= 1
    if format == PRINTgeom:
        fprintf(qh, 9254, cptr(fp), cformat("{appearance {+edge -face} OFF %d %d 1 # Voronoi centers and cells\n"), Int32(numcenters[0]), Int32(numvertices))
    else:
        fprintf(qh, 9255, cptr(fp), cformat("%d\n%d %d 1\n"), Int32(hull_dim(qh) - 1), Int32(numcenters[0]), Int32(set_size(qh, vertices[0])))
    if format == PRINTgeom:
        for _ in range(Int(hull_dim(qh) - 1)):
            real_1(qh, fp, 9256, 0.0)
        fprintf(qh, 9257, cptr(fp), cformat(" 0 # infinity not used\n"))
    else:
        for _ in range(Int(hull_dim(qh) - 1)):
            real_1(qh, fp, 9258, qh_INFINITE)
        fprintf(qh, 9259, cptr(fp), cformat("\n"))
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        printvoronoi_center(qh, fp, format, facet, numfacets, vid)
        facet = ptr(facet, FACET_next)
    if facets:
        var facetp = first_(facets)
        while load[UInt64](facetp):
            var f = load[UInt64](facetp)
            facetp += 8
            if visitid(f) and visitid(f) < numfacets:
                if format == PRINTgeom:
                    fprintf(qh, 9261, cptr(fp), cformat("# %d f%d\n"), Int32(vid), Int32(facet_id(f)))
                    vid += 1
                printcenter(qh, fp, format, 0, f)
    for vertex_i in range(Int(vertex_n)):
        var vertex = elem(vertices[0], Int32(vertex_i))
        var numneighbors: Int32 = 0
        var numinf = 0
        if vertex:
            order_vertexneighbors(qh, vertex)
            var neighborp = first_(ptr(vertex, VERTEX_neighbors))
            while load[UInt64](neighborp):
                var neighbor = load[UInt64](neighborp)
                neighborp += 8
                if visitid(neighbor) == 0:
                    numinf = 1
                elif visitid(neighbor) < numfacets:
                    numneighbors += 1
        if format == PRINTgeom:
            if vertex:
                fprintf(qh, 9262, cptr(fp), cformat("%d"), Int32(numneighbors))
                var neighborp = first_(ptr(vertex, VERTEX_neighbors))
                while load[UInt64](neighborp):
                    var neighbor = load[UInt64](neighborp)
                    neighborp += 8
                    if visitid(neighbor) and visitid(neighbor) < numfacets:
                        fprintf(qh, 9263, cptr(fp), cformat(" %d"), Int32(visitid(neighbor)))
                fprintf(qh, 9264, cptr(fp), cformat(" # p%d(v%d)\n"), Int32(vertex_i), Int32(vertex_id(vertex)))
            else:
                fprintf(qh, 9265, cptr(fp), cformat(" # p%d is coplanar or isolated\n"), Int32(vertex_i))
        else:
            if numinf:
                numneighbors += 1
            fprintf(qh, 9266, cptr(fp), cformat("%d"), Int32(numneighbors))
            if vertex:
                var neighborp = first_(ptr(vertex, VERTEX_neighbors))
                while load[UInt64](neighborp):
                    var neighbor = load[UInt64](neighborp)
                    neighborp += 8
                    if visitid(neighbor) == 0:
                        if numinf:
                            numinf = 0
                            fprintf(qh, 9267, cptr(fp), cformat(" %d"), Int32(visitid(neighbor)))
                    elif visitid(neighbor) < numfacets:
                        fprintf(qh, 9268, cptr(fp), cformat(" %d"), Int32(visitid(neighbor)))
            fprintf(qh, 9269, cptr(fp), cformat("\n"))
    if format == PRINTgeom:
        fprintf(qh, 9270, cptr(fp), cformat("}\n"))
    set_tempfree(qh, out_ptr(vertices))


def printvnorm(qh: UInt64, fp: UInt64, vertex: UInt64, vertexA: UInt64, centers: UInt64, unbounded: UInt32) raises QhullFailure:
    """qh_printvnorm: print one separating plane of the Voronoi diagram for a pair of input sites."""
    var offset = Array[Float64, 1](fill=0)
    var normal = detvnorm(qh, vertex, vertexA, centers, out_ptr(offset))
    fprintf(qh, 9271, cptr(fp), cformat("%d %d %d "), Int32(2 + hull_dim(qh)), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(pointid(qh, ptr(vertexA, VERTEX_point))))
    for k in range(Int(hull_dim(qh) - 1)):
        real_1(qh, fp, 9272, coord(normal, k))
    real_1(qh, fp, 9273, offset[0])
    fprintf(qh, 9274, cptr(fp), cformat("\n"))


def printvridge(qh: UInt64, fp: UInt64, vertex: UInt64, vertexA: UInt64, centers: UInt64, unbounded: UInt32) raises QhullFailure:
    """qh_printvridge: print one ridge of the Voronoi diagram for a pair of input sites."""
    fprintf(qh, 9275, cptr(fp), cformat("%d %d %d"), Int32(set_size(qh, centers) + 2), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(pointid(qh, ptr(vertexA, VERTEX_point))))
    var facetp = first_(centers)
    while load[UInt64](facetp):
        fprintf(qh, 9276, cptr(fp), cformat(" %d"), Int32(visitid(load[UInt64](facetp))))
        facetp += 8
    fprintf(qh, 9277, cptr(fp), cformat("\n"))


def projectdim3(qh: UInt64, source: UInt64, destination: UInt64):
    """qh_projectdim3: project 2-d 3-d or 4-d point to a 3-d point."""
    var i = 0
    for k in range(Int(hull_dim(qh))):
        if hull_dim(qh) == 4:
            if k != Int(i32(qh, QH_DROPdim)):
                set_coord(destination, i, coord(source, k))
                i += 1
        elif k == Int(i32(qh, QH_DROPdim)):
            set_coord(destination, i, 0.0)
            i += 1
        else:
            set_coord(destination, i, coord(source, k))
            i += 1
    while i < 3:
        set_coord(destination, i, 0.0)
        i += 1


@inline(.always)
def fgets(buf: UInt64, size: Int32, stream: UInt64) -> UInt64:
    return external_call["fgets", UInt64](buf, size, stream)


def readfeasible(qh: UInt64, dim: Int32, curline: UInt64) raises QhullFailure -> Int32:
    """qh_readfeasible: read feasible point from current line and qh.fin."""
    var firstline = Array[UInt8, MAXfirst + 1](fill=0)
    return readfeasible_impl(qh, dim, curline, out_ptr(firstline))


@inline(.never)
def readfeasible_impl(qh: UInt64, dim: Int32, curline: UInt64, firstline: Pointer[UInt8, MutAnyOrigin]) raises QhullFailure -> Int32:
    var isfirst = True
    var linecount: Int32 = 0
    var tokcount: Int32 = 0
    var firstline_p = out_addr(firstline)
    if not u32(qh, QH_HALFspace):
        fprintf(qh, 6070, cptr(ferr(qh)), cformat("qhull input error: feasible point(dim 1 coords) is only valid for halfspace intersection\n"))
        errexit(qh, qh_ERRinput)
    if ptr(qh, QH_feasible_string):
        fprintf(qh, 7057, cptr(ferr(qh)), cformat("qhull input warning: feasible point(dim 1 coords) overrides 'Hn,n,n' feasible point for halfspace intersection\n"))
    set_ptr(qh, QH_feasible_point, qh_malloc(UInt64(dim) * 8))
    if not ptr(qh, QH_feasible_point):
        fprintf(qh, 6071, cptr(ferr(qh)), cformat("qhull error: insufficient memory for feasible point\n"))
        errexit(qh, qh_ERRmem)
    var coords = ptr(qh, QH_feasible_point)
    while True:
        var s: UInt64
        if isfirst:
            s = curline
        else:
            s = fgets(firstline_p, Int32(MAXfirst), ptr(qh, QH_fin))
        if not s:
            break
        if isfirst:
            isfirst = False
        else:
            linecount += 1
        while ch(s):
            while isspace(ch(s)):
                s += 1
            var t: UInt64 = 0
            var value = strtod_t(s, t)
            if s == t:
                break
            s = t
            store[Float64](coords, value)
            coords += 8
            tokcount += 1
            if tokcount == dim:
                while isspace(ch(s)):
                    s += 1
                _ = strtod_t(s, t)
                if s != t:
                    fprintf(qh, 6072, cptr(ferr(qh)), cformat("qhull input error: coordinates for feasible point do not finish out the line: %s\n"), cptr(s))
                    errexit(qh, qh_ERRinput)
                return linecount
    fprintf(qh, 6073, cptr(ferr(qh)), cformat("qhull input error: only %d coordinates.  Could not read %d-d feasible point.\n"), Int32(tokcount), Int32(dim))
    errexit(qh, qh_ERRinput)
    return 0


comptime RBOX_COMMAND_SIZE = 256  # sizeof(qh->rbox_command)


@inline(.always)
def memcmp5(s: UInt64, word: UInt64, n: Int) -> Bool:
    """!memcmp(s, word, n)."""
    return external_call["memcmp", Int32](s, word, UInt64(n)) == 0


@inline(.always)
def rbox_command_add(qh: UInt64, s: UInt64):
    """strncat(qh->rbox_command, s, sizeof(qh->rbox_command)-1)."""
    _ = external_call["strncat", UInt64](qh + QH_rbox_command, s, UInt64(RBOX_COMMAND_SIZE - 1))


def readpoints(qh: UInt64, numpoints: IntOut, dimension: IntOut, ismalloc: BoolOut) raises QhullFailure -> UInt64:
    """qh_readpoints: read points from qh.fin into qh.first_point, qh.num_points."""
    var firstline = Array[UInt8, MAXfirst + 1](fill=0)
    return readpoints_impl(qh, numpoints, dimension, ismalloc, out_ptr(firstline))


@inline(.never)
def readpoints_impl(qh: UInt64, numpoints: IntOut, dimension: IntOut, ismalloc: BoolOut,
                    firstline: Pointer[UInt8, MutAnyOrigin]) raises QhullFailure -> UInt64:
    var infinity: UInt64 = 0
    var paraboloid: Float64
    var maxboloid: Float64 = -REALmax
    var coordp: UInt64 = 0
    var offsetp: UInt64 = 0
    var normalp: UInt64 = 0
    var s: UInt64 = 0
    var t: UInt64 = 0
    var firstline_p = out_addr(firstline)
    var diminput: Int32 = 0
    var numinput: Int32 = 0
    var dimfeasible: Int32 = 0
    var firsttext: Int32 = 0
    var firstshort: Int32 = 0
    var firstlong: Int32 = 0
    var firstpoint: Int32 = 0
    var tokcount: Int32 = 0
    var linecount: Int32 = 0
    var coordcount: Int32 = 0
    var isfirst = True
    var wasbegin = False
    var isdelaunay = u32(qh, QH_DELAUNAY) != 0 and not i32(qh, QH_PROJECTinput)
    var fin = ptr(qh, QH_fin)
    if u32(qh, QH_CDDinput):
        while True:
            s = fgets(firstline_p, Int32(MAXfirst), fin)
            if not s:
                break
            linecount += 1
            if u32(qh, QH_HALFspace) and linecount == 1 and isdigit(ch(s)):
                dimfeasible = strtol_s(s)
                while isspace(ch(s)):
                    s += 1
                if strtol_s(s) == 1:
                    linecount += readfeasible(qh, dimfeasible, s)
                else:
                    dimfeasible = 0
            elif memcmp5(firstline_p, cstr("begin"), 5) or memcmp5(firstline_p, cstr("BEGIN"), 5):
                break
            elif not load[UInt8](qh + QH_rbox_command):
                rbox_command_add(qh, s)
        if not s:
            fprintf(qh, 6074, cptr(ferr(qh)), cformat("qhull input error: missing \"begin\" for cdd-formated input\n"))
            errexit(qh, qh_ERRinput)
    while not numinput:
        s = fgets(firstline_p, Int32(MAXfirst), fin)
        if not s:
            break
        linecount += 1
        if memcmp5(s, cstr("begin"), 5) or memcmp5(s, cstr("BEGIN"), 5):
            wasbegin = True
        while ch(s):
            while isspace(ch(s)):
                s += 1
            if not ch(s):
                break
            if not isdigit(ch(s)):
                if not load[UInt8](qh + QH_rbox_command):
                    rbox_command_add(qh, s)
                    firsttext = linecount
                break
            if not diminput:
                diminput = strtol_s(s)
            else:
                numinput = strtol_s(s)
                if numinput == 1 and diminput >= 2 and u32(qh, QH_HALFspace) and not u32(qh, QH_CDDinput):
                    linecount += readfeasible(qh, diminput, s)  # checks if ok
                    dimfeasible = diminput
                    diminput = 0
                    numinput = 0
                else:
                    break
    if not s:
        fprintf(qh, 6075, cptr(ferr(qh)), cformat("qhull input error: short input file.  Did not find dimension and number of points\n"))
        errexit(qh, qh_ERRinput)
    if diminput > numinput:
        var tempi = diminput  # exchange dim and n, e.g., for cdd input format
        diminput = numinput
        numinput = tempi
    if diminput < 2:
        fprintf(qh, 6220, cptr(ferr(qh)), cformat("qhull input error: dimension %d (first or smaller number) should be at least 2\n"), Int32(diminput))
        errexit(qh, qh_ERRinput)
    if numinput < 1 or numinput > qh_POINTSmax:
        fprintf(qh, 6411, cptr(ferr(qh)), cformat("qhull input error: expecting between 1 and %d points.  Got %d %d-d points\n"), Int32(qh_POINTSmax), Int32(numinput), Int32(diminput))
        errexit(qh, qh_ERRinput)
        # same error message in qh_initqhull_globals
    if isdelaunay and u32(qh, QH_HALFspace):
        fprintf(qh, 6037, cptr(ferr(qh)), cformat("qhull option error (qh_readpoints): can not use Delaunay('d') or Voronoi('v') with halfspace intersection('H')\n"))
        errexit(qh, qh_ERRinput)
        # otherwise corrupted memory allocations, same error message as in qh_initqhull_globals
    elif isdelaunay:
        set_u32(qh, QH_PROJECTdelaunay, 0)
        if u32(qh, QH_CDDinput):
            dimension[] = diminput
        else:
            dimension[] = diminput + 1
        numpoints[] = numinput
        if u32(qh, QH_ATinfinity):
            numpoints[] = numpoints[] + 1
    elif u32(qh, QH_HALFspace):
        dimension[] = diminput - 1
        numpoints[] = numinput
        if diminput < 3:
            fprintf(qh, 6221, cptr(ferr(qh)), cformat("qhull input error: dimension %d (first number, includes offset) should be at least 3 for halfspaces\n"), Int32(diminput))
            errexit(qh, qh_ERRinput)
        if dimfeasible:
            if dimfeasible != dimension[]:
                fprintf(qh, 6222, cptr(ferr(qh)), cformat("qhull input error: dimension %d of feasible point is not one less than dimension %d for halfspaces\n"), Int32(dimfeasible), Int32(diminput))
                errexit(qh, qh_ERRinput)
        else:
            setfeasible(qh, dimension[])
    else:
        if u32(qh, QH_CDDinput):
            dimension[] = diminput - 1
        else:
            dimension[] = diminput
        numpoints[] = numinput
    set_i32(qh, QH_normal_size, dimension[] * 8)  # for tracing with qh_printpoint
    if u32(qh, QH_HALFspace):
        coordp = qh_malloc(UInt64(i32(qh, QH_normal_size)) + 8)
        set_ptr(qh, QH_half_space, coordp)
        if u32(qh, QH_CDDinput):
            offsetp = coordp
            normalp = offsetp + 8
        else:
            normalp = coordp
            offsetp = normalp + UInt64(dimension[]) * 8
    set_i32(qh, QH_maxline, diminput * (REALdigits + 5))
    if i32(qh, QH_maxline) < 500:
        set_i32(qh, QH_maxline, 500)
    set_ptr(qh, QH_line, qh_malloc(UInt64(i32(qh, QH_maxline) + 1)))
    ismalloc[] = 1  # use malloc since memory not setup
    var points = qh_malloc(UInt64(Int(numpoints[]) * Int(dimension[])) * 8)  # numinput, diminput >= 2 by QH6220
    var coords = points
    set_ptr(qh, QH_temp_malloc, points)
    if not coords or not ptr(qh, QH_line) or (u32(qh, QH_HALFspace) and not ptr(qh, QH_half_space)):
        fprintf(qh, 6076, cptr(ferr(qh)), cformat("qhull error: insufficient memory to read %d points\n"), Int32(numinput))
        errexit(qh, qh_ERRmem)
    if isdelaunay and u32(qh, QH_ATinfinity):
        infinity = points + UInt64(Int(numinput) * Int(dimension[])) * 8
        var k = Int(dimension[]) - 1
        while k:
            k -= 1
            set_coord(infinity, k, 0.0)
    var maxcount = numinput * diminput
    paraboloid = 0.0
    var line = ptr(qh, QH_line)
    while True:
        if not isfirst:
            s = fgets(line, i32(qh, QH_maxline), fin)
        if not s:
            break
        if not isfirst:
            linecount += 1
            if ch(s) == UInt8(ord("e")) or ch(s) == UInt8(ord("E")):
                if memcmp5(s, cstr("end"), 3) or memcmp5(s, cstr("END"), 3):
                    if u32(qh, QH_CDDinput):
                        break
                    elif wasbegin:
                        fprintf(qh, 7058, cptr(ferr(qh)), cformat("qhull input warning: the input appears to be in cdd format.  If so, use 'Fd'\n"))
        var islong = False
        while ch(s):
            while isspace(ch(s)):
                s += 1
            var value = strtod_t(s, t)
            if s == t:
                if not load[UInt8](qh + QH_rbox_command):
                    rbox_command_add(qh, s)
                if ch(s) and not firsttext:
                    firsttext = linecount
                if not islong and not firstshort and coordcount:
                    firstshort = linecount
                break
            if not firstpoint:
                firstpoint = linecount
            s = t
            tokcount += 1
            if tokcount > maxcount:
                continue
            if u32(qh, QH_HALFspace):
                if u32(qh, QH_CDDinput):
                    store[Float64](coordp, -value)  # both coefficients and offset
                else:
                    store[Float64](coordp, value)
                coordp += 8
            else:
                store[Float64](coords, value)
                coords += 8
                if u32(qh, QH_CDDinput) and not coordcount:
                    if value != 1.0:
                        fprintf(qh, 6077, cptr(ferr(qh)), cformat("qhull input error: for cdd format, point at line %d does not start with '1'\n"), Int32(linecount))
                        errexit(qh, qh_ERRinput)
                    coords -= 8
                elif isdelaunay:
                    paraboloid += value * value
                    if u32(qh, QH_ATinfinity):
                        if u32(qh, QH_CDDinput):
                            set_coord(infinity, Int(coordcount) - 1, coord(infinity, Int(coordcount) - 1) + value)
                        else:
                            set_coord(infinity, Int(coordcount), coord(infinity, Int(coordcount)) + value)
            coordcount += 1
            if coordcount == diminput:
                coordcount = 0
                if isdelaunay:
                    store[Float64](coords, paraboloid)
                    coords += 8
                    if paraboloid > maxboloid:
                        maxboloid = paraboloid
                    paraboloid = 0.0
                elif u32(qh, QH_HALFspace):
                    var nextp = Array[UInt64, 1](fill=coords)
                    if not sethalfspace(qh, dimension[], coords, out_ptr(nextp), normalp, offsetp,
                                        ptr(qh, QH_feasible_point)):
                        fprintf(qh, 8048, cptr(ferr(qh)), cformat("The halfspace was on line %d\n"), Int32(linecount))
                        if wasbegin:
                            fprintf(qh, 8049, cptr(ferr(qh)), cformat("The input appears to be in cdd format.  If so, you should use option 'Fd'\n"))
                        errexit(qh, qh_ERRinput)
                    coords = nextp[0]
                    coordp = ptr(qh, QH_half_space)
                while isspace(ch(s)):
                    s += 1
                if ch(s):
                    islong = True
                    if not firstlong:
                        firstlong = linecount
        if not islong and not firstshort and coordcount:
            firstshort = linecount
        if not isfirst and Int64(s) - Int64(line) >= Int64(i32(qh, QH_maxline)):
            fprintf(qh, 6078, cptr(ferr(qh)), cformat("qhull input error: line %d contained more than %d characters\n"), Int32(linecount), Int32(Int64(s) - Int64(line)))  # WARN64
            errexit(qh, qh_ERRinput)
        isfirst = False
    if load[UInt8](qh + QH_rbox_command):
        # remove \n, previous qh_errexit's display command as two lines
        store[UInt8](qh + QH_rbox_command + UInt64(strlen(qh + QH_rbox_command) - 1), 0)
    if tokcount != maxcount:
        var newnum = Int32(fmin_(Float64(numinput), Float64(tokcount // diminput)))
        if u32(qh, QH_ALLOWshort):
            fprintf(qh, 7073, cptr(ferr(qh)), cformat("qhull warning: instead of %d points in %d-d, input contains %d points and %d extra coordinates.\n"), Int32(numinput), Int32(diminput), Int32(tokcount // diminput), Int32(tokcount % diminput))
        else:
            fprintf(qh, 6410, cptr(ferr(qh)), cformat("qhull error: instead of %d points in %d-d, input contains %d points and %d extra coordinates.\n"), Int32(numinput), Int32(diminput), Int32(tokcount // diminput), Int32(tokcount % diminput))
        if firsttext:
            fprintf(qh, 8051, cptr(ferr(qh)), cformat("    Line %d is the first comment.\n"), Int32(firsttext))
        fprintf(qh, 8033, cptr(ferr(qh)), cformat("    Line %d is the first point.\n"), Int32(firstpoint))
        if firstshort:
            fprintf(qh, 8052, cptr(ferr(qh)), cformat("    Line %d is the first short line.\n"), Int32(firstshort))
        if firstlong:
            fprintf(qh, 8053, cptr(ferr(qh)), cformat("    Line %d is the first long line.\n"), Int32(firstlong))
        if u32(qh, QH_ALLOWshort):
            fprintf(qh, 8054, cptr(ferr(qh)), cformat("    Continuing with %d points.\n"), Int32(newnum))
        else:
            fprintf(qh, 8077, cptr(ferr(qh)), cformat("    Override with option 'Qa' (allow-short)\n"))
            errexit(qh, qh_ERRinput)
        numinput = newnum
        if isdelaunay and u32(qh, QH_ATinfinity):
            var k = Int(tokcount % diminput)
            while k:
                k -= 1
                coords -= 8
                set_coord(infinity, k, coord(infinity, k) - load[Float64](coords))
            numpoints[] = newnum + 1
        else:
            coords -= UInt64(tokcount % diminput) * 8
            numpoints[] = newnum
    if isdelaunay and u32(qh, QH_ATinfinity):
        var k = Int(dimension[]) - 1
        while k:
            k -= 1
            set_coord(infinity, k, coord(infinity, k) / Float64(numinput))
        if coords == infinity:
            coords += UInt64(Int(dimension[]) - 1) * 8
        else:
            for kk in range(Int(dimension[]) - 1):
                store[Float64](coords, coord(infinity, kk))
                coords += 8
        store[Float64](coords, maxboloid * 1.1)
        coords += 8
    if external_call["strcmp", Int32](qh + QH_rbox_command, cstr("./rbox D4")) == 0:
        fprintf(qh, 8055, cptr(ferr(qh)), cformat("""
This is the qhull test case.  If any errors or core dumps occur,
recompile qhull with 'make new'.  If errors still occur, there is
an incompatibility.  You should try a different compiler.  You can also
change the choices in user_r.h.  If you discover the source of the problem,
please send mail to qhull_bug@qhull.org.

Type 'qhull' for a short list of options.
"""))
    qh_free(ptr(qh, QH_line))
    set_ptr(qh, QH_line, 0)
    if ptr(qh, QH_half_space):
        qh_free(ptr(qh, QH_half_space))
        set_ptr(qh, QH_half_space, 0)
    set_ptr(qh, QH_temp_malloc, 0)
    if tracing(qh, 1):
        fprintf(qh, 1008, cptr(ferr(qh)), cformat("qh_readpoints: read in %d %d-dimensional points\n"), Int32(numinput), Int32(diminput))
    return points


def setfeasible(qh: UInt64, dim: Int32) raises QhullFailure:
    """qh_setfeasible: set feasible point from qh.feasible_string in "n,n,n" or "n n n" format."""
    var tokcount: Int32 = 0
    var s = ptr(qh, QH_feasible_string)
    if not s:
        fprintf(qh, 6223, cptr(ferr(qh)), cformat("qhull input error: halfspace intersection needs a feasible point.  Either prepend the input with 1 point or use 'Hn,n,n'.  See manual.\n"))
        errexit(qh, qh_ERRinput)
    set_ptr(qh, QH_feasible_point, qh_malloc(UInt64(dim) * 8))
    if not ptr(qh, QH_feasible_point):
        fprintf(qh, 6079, cptr(ferr(qh)), cformat("qhull error: insufficient memory for 'Hn,n,n'\n"))
        errexit(qh, qh_ERRmem)
    var coords = ptr(qh, QH_feasible_point)
    while ch(s):
        var value = strtod_s(s)
        tokcount += 1
        if tokcount > dim:
            fprintf(qh, 7059, cptr(ferr(qh)), cformat("qhull input warning: more coordinates for 'H%s' than dimension %d\n"), cptr(ptr(qh, QH_feasible_string)), Int32(dim))
            break
        store[Float64](coords, value)
        coords += 8
        if ch(s):
            s += 1
    tokcount += 1
    while tokcount <= dim:
        store[Float64](coords, 0.0)
        coords += 8
        tokcount += 1


def skipfacet(qh: UInt64, facet: UInt64) -> Bool:
    """qh_skipfacet: True if facet is not printed (PRINTgood, PRINTneighbors, thresholds)."""
    if u32(qh, QH_PRINTneighbors):
        if flag(facet, FACET_good_BIT):
            return not u32(qh, QH_PRINTgood)
        var neighborp = first_(ptr(facet, FACET_neighbors))
        while load[UInt64](neighborp):
            if flag(load[UInt64](neighborp), FACET_good_BIT):
                return False
            neighborp += 8
        return True
    elif u32(qh, QH_PRINTgood):
        return not flag(facet, FACET_good_BIT)
    elif not ptr(facet, FACET_normal):
        return True
    return not inthresholds(qh, ptr(facet, FACET_normal), out_at[Float64](0))


def skipfilename(qh: UInt64, filename: UInt64) raises QhullFailure -> UInt64:
    """qh_skipfilename: returns pointer to character after filename (quoted or unquoted)."""
    var s = filename
    while ch(s) and isspace(ch(s)):
        s += 1
    var c = ch(s)
    s += 1
    if c == 0:
        fprintf(qh, 6204, cptr(ferr(qh)), cformat("qhull input error: filename expected, none found.\n"))
        errexit(qh, qh_ERRinput)
    if c == UInt8(ord("'")) or c == UInt8(ord('"')):
        while ch(s) != c or load[UInt8](s - 1) == UInt8(ord("\\")):
            if not ch(s):
                fprintf(qh, 6203, cptr(ferr(qh)), cformat("qhull input error: missing quote after filename -- %s\n"), cptr(filename))
                errexit(qh, qh_ERRinput)
            s += 1
        s += 1
    else:
        while ch(s) and not isspace(ch(s)):
            s += 1
    return s
