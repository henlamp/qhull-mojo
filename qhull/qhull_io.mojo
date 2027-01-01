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
from qhull import cstr, errexit, fprintf, maybe, qh_free, qh_malloc
from qhull_layout import *
from qhull_global import (
    PRINTnone, PRINTarea, PRINTaverage, PRINTcoplanars, PRINTcentrums, PRINTfacets, PRINTfacets_xridge,
    PRINTgeom, PRINTids, PRINTinner, PRINTneighbors, PRINTnormals, PRINTouter, PRINTmaple, PRINTincidences,
    PRINTmathematica, PRINTmerges, PRINToff, PRINToptions, PRINTpointintersect, PRINTpointnearest, PRINTpoints,
    PRINTqhull, PRINTsize, PRINTsummary, PRINTtriangles, PRINTvertices, PRINTvneighbors, PRINTextremes, isdigit,
    isspace, strtod_s, strtod_t, strtol_s,
)
from qhull_geom import (
    fabs_, facet_id, ferr, fmax_, getangle, getcenter, getcentrum, nearvertex, normalize2, pointid,
    projectpoint, row, sethyperplane_gauss, vertexneighbors, distplane_value,
)
from qhull_geom2 import (
    crossproduct, distnorm, divzero, facetcenter, getarea, hull_dim, inthresholds, maxsimplex, outerinner,
    printmatrix, printpoints, sethalfspace,
)
from qhull_libqhull import errexit2, printsummary
from qhull_mem import mem_alloc, mem_free, mem_statistics
from qhull_poly import AS_VORONOI, set_index_, otherfacet_, tracing, vertex_id
from qhull_poly2 import (
    AS_CENTRUM, checkpolygon, clearcenters, facet3vertex, findgood_all, fmin_, nextridge3d, point_add,
    pointvertex, ridge_id, triangulate,
)
from qhull_random import strlen
from qhull_set import (
    SETT_SIZE, set_append, set_del, set_dellast, set_delnth, set_in, set_last, set_new_delnthsorted, set_size,
    set_temp, set_tempfree, set_temppop, set_truncate, set_unique, set_zero, set_free,
)
from qhull_sort import sort_array, sort_set
from qhull_stat import (
    allstatistics, collectstatistics, zadd_, printstatistics, printstats, wadd_, wmax_, zinc_, zval_,
)
from refs import CBool, Ref, Set
from structs import DUPLICATE_RIDGE, Facet, MERGE_RIDGE, QhT, Ridge, Vertex

comptime AS_NONE: Int32 = 0  # qh_ASnone
comptime IDunknown: Int32 = -1  # qh_IDunknown
comptime MAXfirst = 200  # qh_MAXfirst
comptime MINradius: Float64 = 0.02  # qh_MINradius
comptime GEOMepsilon: Float64 = 2e-3  # qh_GEOMepsilon
comptime RIDGEall: Int32 = 0  # qh_RIDGEall
comptime RIDGEinner: Int32 = 1  # qh_RIDGEinner
comptime RIDGEouter: Int32 = 2  # qh_RIDGEouter
comptime ORIENTclock = False  # qh_ORIENTclock
comptime MAXnummerge: UInt32 = 511  # qh_MAXnummerge
comptime REALdigits = 16  # qh_REALdigits

# --- helpers ---

@inline(.always)
def visitid(facet: Ref[Facet]) -> UInt32:
    return facet[].visitid


@inline(.always)
def fout(qh: Ref[QhT]) -> Ref[NoneType]:
    return qh[].fout


@inline(.always)
def nummerge(facet: Ref[Facet]) -> UInt32:
    return facet[].nummerge()


@inline(.always)
def coordp(p: Ref[Float64]) -> Float64:
    return p[]


comptime PrintRidgeFn = def(UInt64, UInt64, UInt64, UInt64, UInt64, UInt32) thin abi("C")
comptime RIDGE_CALLBACK: Int32 = 1
comptime NORMAL_CALLBACK: Int32 = 2


@fieldwise_init
struct VoronoiCallback(ImplicitlyCopyable):
    var kind: Int32
    var address: UInt64

    def enabled(self) -> Bool:
        return self.kind != 0 or self.address != 0

    def invoke(self, qh: Ref[QhT], fp: Ref[NoneType], vertex: Ref[Vertex], vertexA: Ref[Vertex], centers: Set[Facet],
               unbounded: Bool) raises QhullFailure:
        if self.kind == RIDGE_CALLBACK:
            printvridge(qh, fp, vertex, vertexA, centers, unbounded)
        elif self.kind == NORMAL_CALLBACK:
            printvnorm(qh, fp, vertex, vertexA, centers, unbounded)
        else:
            var address = self.address
            var callback = Pointer(to=address).unsafe_bitcast[PrintRidgeFn]()[]
            callback(qh.address, fp.address, vertex.address, vertexA.address, centers.address, UInt32(unbounded))


# --- io_r.c ---

def produce_output(qh: Ref[QhT]) raises QhullFailure:
    """qh_produce_output: prints the results of qhull."""
    var tempsize = set_size(qh, qh[].qhmem.tempstack)
    prepare_output(qh)
    produce_output2(qh)
    if set_size(qh, qh[].qhmem.tempstack) != tempsize:
        fprintf(qh, 6206, ferr(qh).address, cformat("qhull internal error (qh_produce_output): temporary sets not empty(%d)\n"), Int32(set_size(qh, qh[].qhmem.tempstack)))
        errexit(qh, qh_ERRqhull)


def produce_output2(qh: Ref[QhT]) raises QhullFailure:
    """qh_produce_output2: prints the results of qhull, without qh_prepare_output."""
    var tempsize = set_size(qh, qh[].qhmem.tempstack)
    _ = external_call["fflush", Int32](UInt64(0))
    if qh[].PRINTsummary:
        printsummary(qh, ferr(qh))
    elif qh[].PRINTout[0] == PRINTnone:
        printsummary(qh, fout(qh))
    for i in range(Int(qh_PRINTEND)):
        printfacets(qh, fout(qh), qh[].PRINTout[i], qh[].facet_list, None, False)
    _ = external_call["fflush", Int32](UInt64(0))
    allstatistics(qh)
    if (qh[].PRINTprecision and not qh[].MERGING
            and (qh[].JOGGLEmax > REALmax / 2 or qh[].RERUN)):
        printstats(qh, ferr(qh), Int(qh[].qhstat.precision), None)
    if qh[].VERIFYoutput and (zval_(qh, Zridge) > 0 or zval_(qh, Zridgemid) > 0):
        printstats(qh, ferr(qh), Int(qh[].qhstat.vridges), None)
    if qh[].PRINTstatistics:
        printstatistics(qh, ferr(qh), cstr(""))
        mem_statistics(qh, ferr(qh))
        var d_1 = SETT_SIZE + (hull_dim(qh) - 1) * SETelemsize
        fprintf(qh, 8040, ferr(qh).address, cformat("\
    size in bytes: merge %d ridge %d vertex %d facet %d\n\
         normal %d ridge vertices %d facet vertices or neighbors %d\n"), Int32(MERGE_SIZE), Int32(RIDGE_SIZE), Int32(VERTEX_SIZE), Int32(FACET_SIZE), Int32(qh[].normal_size), Int32(d_1), Int32(d_1 + SETelemsize))
    if set_size(qh, qh[].qhmem.tempstack) != tempsize:
        fprintf(qh, 6065, ferr(qh).address, cformat("qhull internal error (qh_produce_output2): temporary sets not empty(%d)\n"), Int32(set_size(qh, qh[].qhmem.tempstack)))
        errexit(qh, qh_ERRqhull)


def dfacet(qh: Ref[QhT], id: UInt32) raises QhullFailure:
    """qh_dfacet: print facet by id, for debugging."""
    var facet = qh[].facet_list
    while facet and facet[].next:
        if facet[].id == id:
            printfacet(qh, fout(qh), facet)
            break
        facet = facet[].next


def dvertex(qh: Ref[QhT], id: UInt32) raises QhullFailure:
    """qh_dvertex: print vertex by id, for debugging."""
    var vertex = qh[].vertex_list
    while vertex and vertex[].next:
        if vertex[].id == id:
            printvertex(qh, fout(qh), vertex)
            break
        vertex = vertex[].next


def compare_facetarea(a: Ref[Facet], b: Ref[Facet]) -> Int32:
    """qh_compare_facetarea: orders facets by area (non-area facets first)."""
    if not a[].has(Facet.ISAREA):
        return -1
    if not b[].has(Facet.ISAREA):
        return 1
    if a[].area() > b[].area():
        return 1
    elif a[].area() == b[].area():
        return 0
    return -1


def compare_facetvisit(a: Ref[Facet], b: Ref[Facet]) -> Int32:
    """qh_compare_facetvisit: orders facets by visitid, or by -id if visitid is 0."""
    var i = Int32(a[].visitid)
    if not i:
        i = Int32(UInt32(0) - a[].id)
    var j = Int32(b[].visitid)
    if not j:
        j = Int32(UInt32(0) - b[].id)
    return i - j


def compare_nummerge(a: Ref[Facet], b: Ref[Facet]) -> Int32:
    """qh_compare_nummerge: orders facets by number of merges."""
    return Int32(nummerge(a.of[Facet]())) - Int32(nummerge(b.of[Facet]()))


def copyfilename(qh: Ref[QhT], filename: Ref[UInt8], size: Int32, source: Ref[UInt8], length: Int32) raises QhullFailure:
    """qh_copyfilename: copy filename identified by qh_skipfilename(), remove quotes."""
    var c = source[]
    if length > size + 1:
        fprintf(qh, 6040, ferr(qh).address, cformat("qhull error: filename is more than %d characters, %s\n"), Int32(size - 1), source.address)
        errexit(qh, qh_ERRinput)
    _ = external_call["strncpy", UInt64](filename, source, UInt64(Int(length)))
    filename[Int(length)] = 0
    if c == UInt8(ord("'")) or c == UInt8(ord('"')):
        var s = filename + 1
        var t = filename
        while s[]:
            if s[] == c:
                if s[-1] == UInt8(ord("\\")):
                    t[-1] = c
            else:
                t[] = s[]
                t += 1
            s += 1
        t[] = 0


def countfacets_one(qh: Ref[QhT], facet: Ref[Facet], printall: UInt32, mut numfacets: Int32, mut numsimplicial: Int32,
                    mut totneighbors: Int32, mut numridges: Int32, mut numcoplanars: Int32,
                    mut numtricoplanars: Int32) raises QhullFailure:
    """The loop body of qh_countfacets."""
    if (facet[].has(Facet.VISIBLE) and qh[].NEWfacets) or (not printall and skipfacet(qh, facet)):
        facet[].visitid = 0
    else:
        numfacets += 1
        facet[].visitid = UInt32(numfacets)
        totneighbors += set_size(qh, facet[].neighbors)
        if facet[].has(Facet.SIMPLICIAL):
            numsimplicial += 1
            if facet[].has(Facet.KEEPCENTRUM) and facet[].has(Facet.TRICOPLANAR):
                numtricoplanars += 1
        else:
            numridges += set_size(qh, facet[].ridges)
        if facet[].coplanarset:
            numcoplanars += set_size(qh, facet[].coplanarset)


def countfacets(qh: Ref[QhT], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool, mut numfacetsp: Int32,
                mut numsimplicialp: Int32, mut totneighborsp: Int32, mut numridgesp: Int32, mut numcoplanarsp: Int32,
                mut numtricoplanarsp: Int32) raises QhullFailure:
    """qh_countfacets: count good facets for printing and set visitid (1..numfacets, 0 if skipped)."""
    var numfacets: Int32 = 0
    var numsimplicial: Int32 = 0
    var numridges: Int32 = 0
    var totneighbors: Int32 = 0
    var numcoplanars: Int32 = 0
    var numtricoplanars: Int32 = 0
    var facet = facetlist
    while facet and facet[].next:
        countfacets_one(qh, facet, UInt32(printall), numfacets, numsimplicial, totneighbors, numridges, numcoplanars,
                        numtricoplanars)
        facet = facet[].next
    for facet in facets:
        countfacets_one(qh, facet, UInt32(printall), numfacets, numsimplicial, totneighbors,
                        numridges, numcoplanars, numtricoplanars)
    qh[].visit_id = qh[].visit_id + UInt32(numfacets) + 1
    numfacetsp = numfacets
    numsimplicialp = numsimplicial
    totneighborsp = totneighbors
    numridgesp = numridges
    numcoplanarsp = numcoplanars
    numtricoplanarsp = numtricoplanars


def detvnorm(qh: Ref[QhT], vertex: Ref[Vertex], vertexA: Ref[Vertex], centers: Set[Facet], mut offsetp: Float64) raises QhullFailure -> Ref[Float64]:
    """qh_detvnorm: the normal of the separating hyperplane for the Voronoi ridge between vertex and vertexA."""
    var simplex = Set[Float64]()
    var points = set_temp[Float64](qh, qh[].TEMPsize)
    var nearzero = CBool(False)
    var unbounded = False
    var numcenters: Int32 = 0
    var dim = hull_dim(qh) - 1
    var offset = Float64(0)
    var zero = Float64(0.0)
    var midpoint = qh[].gm_matrix + Int(hull_dim(qh)) * Int(hull_dim(qh))  # last row
    var vpoint = vertex[].point
    var vpointA = vertexA[].point
    for k in range(Int(dim)):
        midpoint[k] = (vpoint[k] + vpointA[k]) / 2
    for facet in centers:
        numcenters += 1
        if not visitid(facet):
            unbounded = True
        else:
            if not facet[].center:
                facet[].center = facetcenter(qh, facet[].vertices)
            set_append(qh, points, facet[].center)
    if numcenters > dim:
        simplex = set_temp[Float64](qh, qh[].TEMPsize)
        set_append(qh, simplex, vpoint)
        if unbounded:
            set_append(qh, simplex, midpoint)
        maxsimplex(qh, dim, points, None, 0, simplex)
        _ = set_delnth(qh, simplex, 0)
    elif numcenters == dim:
        if unbounded:
            set_append(qh, points, midpoint)
        simplex = points
    else:
        fprintf(qh, 6216, ferr(qh).address, cformat("qhull internal error (qh_detvnorm): too few points(%d) to compute separating plane\n"), Int32(numcenters))
        errexit(qh, qh_ERRqhull)
    var i = 0
    var gmcoord = qh[].gm_matrix
    var gm_row = qh[].gm_row
    var point0 = simplex[0]
    for point in simplex:
        if qh[].IStracing >= 4:
            printmatrix_one(qh, point, dim)
        if point != point0:
            gm_row[Int(i)] = gmcoord
            i += 1
            for k in range(Int(dim)):
                gmcoord[] = point[k] - point0[k]
                gmcoord += 1
    gm_row[Int(i)] = gmcoord  # does not overlap midpoint, may be used later for qh_areasimplex
    var normal = gmcoord
    sethyperplane_gauss(qh, dim, gm_row, point0, True, normal, offset, nearzero)
    var inpoint: Ref[Float64]
    if qh[].GOODvertexp == vpointA:
        inpoint = vpointA
    else:
        inpoint = vpoint
    zinc_(qh, Zdistio)
    var dist = distnorm(dim, inpoint, normal, offset)
    if dist > 0:
        offset = -offset
        for k in range(Int(dim)):
            normal[k] = -normal[k]
    if qh[].VERIFYoutput or qh[].PRINTstatistics:
        var pid = pointid(qh, vpoint)
        var pidA = pointid(qh, vpointA)
        if not unbounded:
            zinc_(qh, Zdiststat)
            dist = distnorm(dim, midpoint, normal, offset)
            if dist < 0:
                dist = -dist
            zinc_(qh, Zridgemid)
            wmax_(qh, Wridgemidmax, dist)
            wadd_(qh, Wridgemid, dist)
            if tracing(qh, 4):
                fprintf(qh, 4014, ferr(qh).address, cformat("qh_detvnorm: points %d %d midpoint dist %2.2g\n"), Int32(pid), Int32(pidA), Float64(dist))
            for k in range(Int(dim)):
                midpoint[k] = vpointA[k] - vpoint[k]  # overwrites midpoint!
            normalize2(qh, midpoint, dim, False, None, None)
            var angle = distnorm(dim, midpoint, normal, zero)  # qh_detangle uses dim+1
            if angle < 0.0:
                angle = angle + 1.0
            else:
                angle = angle - 1.0
            if angle < 0.0:
                angle = -angle
            if tracing(qh, 4):
                fprintf(qh, 4015, ferr(qh).address, cformat("qh_detvnorm: points %d %d angle %2.2g nearzero %d\n"), Int32(pid), Int32(pidA), Float64(angle), Int32(nearzero.value))
            if nearzero:
                zinc_(qh, Zridge0)
                wmax_(qh, Wridge0max, angle)
                wadd_(qh, Wridge0, angle)
            else:
                zinc_(qh, Zridgeok)
                wmax_(qh, Wridgeokmax, angle)
                wadd_(qh, Wridgeok, angle)
        if simplex != points:
            var point_i = 0
            for point in points:
                if not set_in(simplex, point):
                    var facet = centers[Int(Int32(point_i))]
                    zinc_(qh, Zdiststat)
                    dist = distnorm(dim, point, normal, offset)
                    if dist < 0:
                        dist = -dist
                    zinc_(qh, Zridge)
                    wmax_(qh, Wridgemax, dist)
                    wadd_(qh, Wridge, dist)
                    if tracing(qh, 4):
                        fprintf(qh, 4016, ferr(qh).address, cformat("qh_detvnorm: points %d %d Voronoi vertex %d dist %2.2g\n"), Int32(pid), Int32(pidA), Int32(visitid(facet)), Float64(dist))
                point_i += 1
    offsetp = offset
    if simplex != points:
        set_tempfree(qh, simplex)
    set_tempfree(qh, points)
    return normal


def detvridge(qh: Ref[QhT], vertex: Ref[Vertex]) raises QhullFailure -> Set[Facet]:
    """qh_detvridge: the Voronoi centers (facets) of vertex's neighbors, sorted by visitid; an
    unbounded ridge gets one facet with visitid 0."""
    var centers = set_temp[Facet](qh, qh[].TEMPsize)
    var tricenters = set_temp[Float64](qh, qh[].TEMPsize)
    var firstinf = True
    for neighbor in vertex[].neighbors:
        if neighbor[].has(Facet.SEEN):
            if visitid(neighbor):
                if (not neighbor[].has(Facet.TRICOPLANAR)
                        or set_unique(qh, tricenters, neighbor[].center)):
                    set_append(qh, centers, neighbor)
            elif firstinf:
                firstinf = False
                set_append(qh, centers, neighbor)
    sort_set[compare_facetvisit](qh, centers)
    set_tempfree(qh, tricenters)
    return centers


def detvridge3(qh: Ref[QhT], atvertex: Ref[Vertex], vertex: Ref[Vertex]) raises QhullFailure -> Set[Facet]:
    """qh_detvridge3: the Voronoi centers of a 3-d Voronoi ridge, in adjacency order around the ridge."""
    var centers = set_temp[Facet](qh, qh[].TEMPsize)
    var tricenters = set_temp[Float64](qh, qh[].TEMPsize)
    var facet: Ref[Facet] = None
    var neighbor: Ref[Facet]
    var firstinf = True
    for neighbor in atvertex[].neighbors:
        neighbor[].put(Facet.SEEN2, False)
    var neighborp = vertex[].neighbors.first()
    neighbor = neighborp[]
    while neighbor:
        if not neighbor[].has(Facet.SEEN2):
            facet = neighbor
            break
        neighborp += 1
        neighbor = neighborp[]
    while facet:
        facet[].put(Facet.SEEN2, True)
        if neighbor[].has(Facet.SEEN):
            if visitid(facet):
                if (not facet[].has(Facet.TRICOPLANAR)
                        or set_unique(qh, tricenters, facet[].center)):
                    set_append(qh, centers, facet)
            elif firstinf:
                firstinf = False
                set_append(qh, centers, facet)
        neighborp = facet[].neighbors.first()
        neighbor = neighborp[]
        while neighbor:
            if not neighbor[].has(Facet.SEEN2):
                if set_in(vertex[].neighbors, neighbor):
                    break
                else:
                    neighbor[].put(Facet.SEEN2, True)
            neighborp += 1
            neighbor = neighborp[]
        facet = neighbor
    if qh[].CHECKfrequently:
        for neighbor in vertex[].neighbors:
            if not neighbor[].has(Facet.SEEN2):
                fprintf(qh, 6217, ferr(qh).address, cformat("qhull internal error (qh_detvridge3): neighbors of vertex p%d are not connected at facet %d\n"), Int32(pointid(qh, vertex[].point)), Int32(facet_id(neighbor)))
                errexit(qh, qh_ERRqhull, neighbor, None)
    for neighbor in atvertex[].neighbors:
        neighbor[].put(Facet.SEEN2, True)
    set_tempfree(qh, tricenters)
    return centers


def eachvoronoi(qh: Ref[QhT], fp: Ref[NoneType], printvridge: VoronoiCallback, atvertex: Ref[Vertex], visitall: Bool,
                innerouter: Int32, inorder: Bool) raises QhullFailure -> Int32:
    """qh_eachvoronoi: visit the Voronoi ridges of atvertex; calls printvridge (if not NULL) for each."""
    var unbounded: Bool
    var count: Int32
    var tricenters = set_temp[Float64](qh, qh[].TEMPsize)
    var centers: Set[Facet]
    var firstinf: Bool
    var numfacets = UInt32(qh[].num_facets)
    var totridges: Int32 = 0
    qh[].vertex_visit = qh[].vertex_visit + 1
    atvertex[].put(Vertex.SEEN, True)
    if visitall:
        var vertex = qh[].vertex_list
        while vertex and vertex[].next:
            vertex[].put(Vertex.SEEN, False)
            vertex = vertex[].next
    for neighbor in atvertex[].neighbors:
        if visitid(neighbor) < numfacets:
            neighbor[].put(Facet.SEEN, True)
    for neighbor in atvertex[].neighbors:
        if not neighbor[].has(Facet.SEEN):
            continue
        for vertex in neighbor[].vertices:
            if vertex[].visitid != qh[].vertex_visit and not vertex[].has(Vertex.SEEN):
                vertex[].visitid = qh[].vertex_visit
                count = 0
                firstinf = True
                set_truncate(qh, tricenters, 0)
                for neighborA in vertex[].neighbors:
                    if neighborA[].has(Facet.SEEN):
                        if visitid(neighborA):
                            if (not neighborA[].has(Facet.TRICOPLANAR)
                                    or set_unique(qh, tricenters, neighborA[].center)):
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
                        fprintf(qh, 4017, ferr(qh).address, cformat("qh_eachvoronoi: Voronoi ridge of %d vertices between sites %d and %d\n"), Int32(count), Int32(pointid(qh, atvertex[].point)), Int32(pointid(qh, vertex[].point)))
                    if printvridge.enabled():
                        if inorder and hull_dim(qh) == 3 + 1:  # 3-d Voronoi diagram
                            centers = detvridge3(qh, atvertex, vertex)
                        else:
                            centers = detvridge(qh, vertex)
                        printvridge.invoke(qh, fp, atvertex, vertex, centers, unbounded)
                        set_tempfree(qh, centers)
    for neighbor in atvertex[].neighbors:
        neighbor[].put(Facet.SEEN, False)
    set_tempfree(qh, tricenters)
    return totridges


def eachvoronoi_all(qh: Ref[QhT], fp: Ref[NoneType], printvridge: VoronoiCallback, isUpper: Bool, innerouter: Int32,
                    inorder: Bool) raises QhullFailure -> Int32:
    """qh_eachvoronoi_all: visit all Voronoi ridges; returns the number of ridges."""
    var numcenters: Int32 = 1  # vertex 0 is vertex-at-infinity
    var totridges: Int32 = 0
    clearcenters(qh, AS_VORONOI)
    vertexneighbors(qh)
    if qh[].visit_id < UInt32(qh[].num_facets):
        qh[].visit_id = UInt32(qh[].num_facets)
    var facet = qh[].facet_list
    while facet and facet[].next:
        facet[].visitid = 0
        facet[].put(Facet.SEEN, False)
        facet[].put(Facet.SEEN2, True)
        facet = facet[].next
    facet = qh[].facet_list
    while facet and facet[].next:
        if facet[].has(Facet.UPPERDELAUNAY) == isUpper:
            facet[].visitid = UInt32(numcenters)
            numcenters += 1
        facet = facet[].next
    var vertex = qh[].vertex_list
    while vertex and vertex[].next:
        vertex[].put(Vertex.SEEN, False)
        vertex = vertex[].next
    vertex = qh[].vertex_list
    while vertex and vertex[].next:
        if not (qh[].GOODvertex > 0
                and Int32(pointid(qh, vertex[].point)) + 1 != qh[].GOODvertex):
            totridges += eachvoronoi(qh, fp, printvridge, vertex, False, innerouter, inorder)
        vertex = vertex[].next
    return totridges


def facet2point(qh: Ref[QhT], facet: Ref[Facet], mut point0: Ref[Float64], mut point1: Ref[Float64], mut mindist: Float64) raises QhullFailure:
    """qh_facet2point: the two projected vertices of a 2-d facet, and the minimum distance."""
    var vertex0: Ref[Vertex]
    var vertex1: Ref[Vertex]
    var dist: Float64
    if facet[].has(Facet.TOPORIENT) != ORIENTclock:
        vertex0 = facet[].vertices[0]
        vertex1 = facet[].vertices[1]
    else:
        vertex1 = facet[].vertices[0]
        vertex0 = facet[].vertices[1]
    zadd_(qh, Zdistio, 2)
    dist = distplane_value(qh, vertex0[].point, facet)
    mindist = dist
    point0 = projectpoint(qh, vertex0[].point, facet, dist)
    dist = distplane_value(qh, vertex1[].point, facet)
    if dist < mindist:
        mindist = dist
    point1 = projectpoint(qh, vertex1[].point, facet, dist)


def facetvertices_add(qh: Ref[QhT], facet: Ref[Facet], mut vertices: Set[Vertex]) raises QhullFailure:
    for vertex in facet[].vertices:
        if vertex[].visitid != qh[].vertex_visit:
            vertex[].visitid = qh[].vertex_visit
            set_append(qh, vertices, vertex)


def facetvertices(qh: Ref[QhT], facetlist: Ref[Facet], facets: Set[Facet], allfacets: Bool) raises QhullFailure -> Set[Vertex]:
    """qh_facetvertices: a temporary set of the vertices of facetlist and facets."""
    var vertices: Set[Vertex]
    qh[].vertex_visit = qh[].vertex_visit + 1
    if facetlist == qh[].facet_list and allfacets and not facets:
        vertices = set_temp[Vertex](qh, qh[].num_vertices)
        var vertex = qh[].vertex_list
        while vertex and vertex[].next:
            vertex[].visitid = qh[].vertex_visit
            set_append(qh, vertices, vertex)
            vertex = vertex[].next
    else:
        vertices = set_temp[Vertex](qh, qh[].TEMPsize)
        var facet = facetlist
        while facet and facet[].next:
            if allfacets or not skipfacet(qh, facet):
                facetvertices_add(qh, facet, vertices)
            facet = facet[].next
    if facets:
        for facet in facets:
            if allfacets or not skipfacet(qh, facet):
                facetvertices_add(qh, facet, vertices)
    return vertices


def geomplanes(qh: Ref[QhT], facet: Ref[Facet], mut outerplane: Float64, mut innerplane: Float64) raises QhullFailure:
    """qh_geomplanes: the outer and inner planes for Geomview output."""
    if qh[].MERGING or qh[].JOGGLEmax < REALmax / 2:
        outerinner(qh, facet, maybe(outerplane), maybe(innerplane))
        var radius = qh[].PRINTradius
        if qh[].JOGGLEmax < REALmax / 2:
            radius -= qh[].JOGGLEmax * sqrt(Float64(hull_dim(qh)))  # already accounted for in qh_outerinner()
        outerplane += radius
        innerplane -= radius
        if qh[].PRINTcoplanar or qh[].PRINTspheres:
            outerplane += qh[].MAXabs_coord * GEOMepsilon
            innerplane -= qh[].MAXabs_coord * GEOMepsilon
    else:
        outerplane = 0
        innerplane = 0


def markkeep(qh: Ref[QhT], facetlist: Ref[Facet]) raises QhullFailure:
    """qh_markkeep: restrict good facets for qh.KEEParea, qh.KEEPmerge, and qh.KEEPminArea."""
    var facets = set_temp[Facet](qh, qh[].num_facets)
    var count: Int32
    if tracing(qh, 2):
        fprintf(qh, 2006, ferr(qh).address, cformat("qh_markkeep: only keep %d largest and/or %d most merged facets and/or min area %.2g\n"), Int32(qh[].KEEParea), Int32(qh[].KEEPmerge), Float64(qh[].KEEPminArea))
    var facet = facetlist
    while facet and facet[].next:
        if not facet[].has(Facet.VISIBLE) and facet[].has(Facet.GOOD):
            set_append(qh, facets, facet)
        facet = facet[].next
    var size = set_size(qh, facets)
    if qh[].KEEParea:
        sort_array[compare_facetarea](facets.first(), Int(size))
        count = size - qh[].KEEParea
        if count > 0:
            var facetp = facets.first()
            while facetp[]:
                facetp[][].put(Facet.GOOD, False)
                facetp += 1
                count -= 1
                if count == 0:
                    break
    if qh[].KEEPmerge:
        sort_array[compare_nummerge](facets.first(), Int(size))
        count = size - qh[].KEEPmerge
        if count > 0:
            var facetp = facets.first()
            while facetp[]:
                facetp[][].put(Facet.GOOD, False)
                facetp += 1
                count -= 1
                if count == 0:
                    break
    if qh[].KEEPminArea < REALmax / 2:
        for f in facets:
            if not f[].has(Facet.ISAREA) or f[].area() < qh[].KEEPminArea:
                f[].put(Facet.GOOD, False)
    set_tempfree(qh, facets)
    count = 0
    facet = facetlist
    while facet and facet[].next:
        if facet[].has(Facet.GOOD):
            count += 1
        facet = facet[].next
    qh[].num_good = count


def markvoronoi(qh: Ref[QhT], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool, mut isLowerp: CBool,
                mut numcentersp: Int32) raises QhullFailure -> Set[Vertex]:
    """qh_markvoronoi: mark the Voronoi vertices (facet visitid) for printing; returns qh_pointvertex."""
    var numcenters: Int32 = 0
    var isLower = False
    qh[].printoutnum = qh[].printoutnum + 1
    clearcenters(qh, AS_VORONOI)  # in case, qh_printvdiagram2 called by user
    vertexneighbors(qh)
    var vertices = pointvertex(qh)
    if qh[].ATinfinity:
        vertices[Int(qh[].num_points - 1)] = None
    qh[].visit_id = qh[].visit_id + 1
    if qh[].visit_id < UInt32(qh[].num_facets):
        qh[].visit_id = UInt32(qh[].num_facets)
    var facet = facetlist
    while facet and facet[].next:
        if printall or not skipfacet(qh, facet):
            if not facet[].has(Facet.UPPERDELAUNAY):
                isLower = True
                break
        facet = facet[].next
    if facets:
        for f in facets:
            if printall or not skipfacet(qh, f):
                if not f[].has(Facet.UPPERDELAUNAY):
                    isLower = True
                    break
    facet = qh[].facet_list
    while facet and facet[].next:
        if facet[].normal and (facet[].has(Facet.UPPERDELAUNAY) == isLower):
            facet[].visitid = 0  # facetlist or facets may overwrite
        else:
            facet[].visitid = qh[].visit_id
        facet[].put(Facet.SEEN, False)
        facet[].put(Facet.SEEN2, True)
        facet = facet[].next
    numcenters += 1  # qh_INFINITE
    facet = facetlist
    while facet and facet[].next:
        if printall or not skipfacet(qh, facet):
            facet[].visitid = UInt32(numcenters)
            numcenters += 1
        facet = facet[].next
    if facets:
        for f in facets:
            if printall or not skipfacet(qh, f):
                f[].visitid = UInt32(numcenters)
                numcenters += 1
    isLowerp = isLower
    numcentersp = numcenters
    if tracing(qh, 2):
        fprintf(qh, 2007, ferr(qh).address, cformat("qh_markvoronoi: isLower %d numcenters %d\n"), Int32(isLower), Int32(numcenters))
    return vertices


def order_vertexneighbors(qh: Ref[QhT], vertex: Ref[Vertex]) raises QhullFailure:
    """qh_order_vertexneighbors: order facet neighbors of vertex by 2-d (orientation), 3-d (adjacency),
    or n-d (f.visitid,id)."""
    if tracing(qh, 4):
        fprintf(qh, 4018, ferr(qh).address, cformat("qh_order_vertexneighbors: order facet neighbors of v%d by 2-d (orientation), 3-d (adjacency), or n-d (f.visitid,id)\n"), Int32(vertex_id(vertex)))
    if not qh[].VERTEXneighbors:
        fprintf(qh, 6428, ferr(qh).address, cformat("qhull internal error (qh_order_vertexneighbors): call qh_vertexneighbors before calling qh_order_vertexneighbors\n"))
        errexit(qh, qh_ERRqhull)
    if hull_dim(qh) == 2:
        var facetA = vertex[].neighbors[0]
        var vertexA: Ref[Vertex]
        if facetA[].has(Facet.TOPORIENT) != ORIENTclock:
            vertexA = facetA[].vertices[0]
        else:
            vertexA = facetA[].vertices[1]
        if vertexA != vertex:
            var facetB = vertex[].neighbors[1]
            vertex[].neighbors[0] = facetB
            vertex[].neighbors[1] = facetA
    elif hull_dim(qh) == 3:
        var newset = set_temp[Facet](qh, set_size(qh, vertex[].neighbors))
        var facet = set_dellast(vertex[].neighbors)
        set_append(qh, newset, facet)
        while set_size(qh, vertex[].neighbors):
            var neighborp = vertex[].neighbors.first()
            var neighbor = neighborp[]
            while neighbor:
                if set_in(facet[].neighbors, neighbor):
                    _ = set_del(vertex[].neighbors, neighbor)
                    set_append(qh, newset, neighbor)
                    facet = neighbor
                    break
                neighborp += 1
                neighbor = neighborp[]
            if not neighbor:
                fprintf(qh, 6066, ferr(qh).address, cformat("qhull internal error (qh_order_vertexneighbors): no neighbor of v%d for f%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet)))
                errexit(qh, qh_ERRqhull, facet, None)
        set_free(qh, vertex[].neighbors)
        _ = set_temppop[Facet](qh)
        vertex[].neighbors = newset
    else:  # qh.hull_dim >= 4
        var numneighbors = set_size(qh, vertex[].neighbors)
        sort_array[compare_facetvisit](vertex[].neighbors.first(), Int(numneighbors))


def prepare_output(qh: Ref[QhT]) raises QhullFailure:
    """qh_prepare_output: prepare for qh_produce_output2 (triangulate, good facets, area, keep, statistics)."""
    if qh[].VORONOI:
        clearcenters(qh, AS_VORONOI)  # must be before qh_triangulate
        vertexneighbors(qh)
    if qh[].TRIangulate and not qh[].hasTriangulation:
        triangulate(qh)
        if qh[].VERIFYoutput and not qh[].CHECKfrequently:
            checkpolygon(qh, qh[].facet_list)
    findgood_all(qh, qh[].facet_list)
    if qh[].GETarea:
        getarea(qh, qh[].facet_list)
    if qh[].KEEParea or qh[].KEEPmerge or qh[].KEEPminArea < REALmax / 2:
        markkeep(qh, qh[].facet_list)
    if qh[].PRINTstatistics:
        collectstatistics(qh)


@inline(.always)
def real_1(qh: Ref[QhT], fp: Ref[NoneType], msgcode: Int32, value: Float64) raises QhullFailure:
    """qh_fprintf(qh, fp, msgcode, qh_REAL_1, value)."""
    fprintf(qh, msgcode, fp.address, cformat("%6.16g "), Float64(value))


def printafacet_norm(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], offset: Float64) raises QhullFailure:
    """LABELprintnorm of qh_printafacet: the hyperplane of facet with offset."""
    if not facet[].normal:
        fprintf(qh, 9017, fp.address, cformat("no normal for facet f%d\n"), Int32(facet_id(facet)))
        return
    var normal = facet[].normal
    if qh[].CDDoutput:
        real_1(qh, fp, 9018, -offset)
        for k in range(Int(hull_dim(qh))):
            real_1(qh, fp, 9019, -normal[k])
    else:
        for k in range(Int(hull_dim(qh))):
            real_1(qh, fp, 9020, normal[k])
        real_1(qh, fp, 9021, offset)
    fprintf(qh, 9022, fp.address, cformat("\n"))


def printafacet_infinite(qh: Ref[QhT], fp: Ref[NoneType]) raises QhullFailure:
    """LABELprintinfinite of qh_printafacet."""
    for _ in range(Int(hull_dim(qh))):
        real_1(qh, fp, 9026, qh_INFINITE)
    fprintf(qh, 9027, fp.address, cformat("\n"))


@inline(.never)
def printmatrix_one(qh: Ref[QhT], row: Ref[Float64], dim: Int32) raises QhullFailure:
    var rows = row
    printmatrix(qh, ferr(qh), cstr("qh_detvnorm: Voronoi vertex or midpoint"), Ref(to=rows), 1, dim)


@inline(.never)
def printafacet_geom(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], mut color: Array[Float64, 4]) raises QhullFailure:
    var colorp = Ref(to=color[0])
    var normal = facet[].normal
    var k = Int(hull_dim(qh))
    while k > 0:
        k -= 1
        var c = (normal[k] + 1.0) / 2.0
        if c < -1.0:
            c = -1.0
        if c > 1.0:
            c = 1.0
        colorp[k] = c
    projectdim3(qh, colorp, colorp)
    if qh[].PRINTdim != hull_dim(qh):
        normalize2(qh, colorp, 3, True, None, None)
    if hull_dim(qh) <= 2:
        printfacet2geom(qh, fp, facet, colorp)
    elif hull_dim(qh) == 3:
        if facet[].has(Facet.SIMPLICIAL):
            printfacet3geom_simplicial(qh, fp, facet, colorp)
        else:
            printfacet3geom_nonsimplicial(qh, fp, facet, colorp)
    else:
        if facet[].has(Facet.SIMPLICIAL):
            printfacet4geom_simplicial(qh, fp, facet, colorp)
        else:
            printfacet4geom_nonsimplicial(qh, fp, facet, colorp)


def printafacet(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facet: Ref[Facet], printall: Bool) raises QhullFailure:
    """qh_printafacet: print facet to fp in the given format (qh_PRINT)."""
    if not printall and skipfacet(qh, facet):
        return
    if facet[].has(Facet.VISIBLE) and qh[].NEWfacets and format != PRINTfacets:
        return
    qh[].printoutnum = qh[].printoutnum + 1
    if format == PRINTarea:
        if facet[].has(Facet.ISAREA):
            real_1(qh, fp, 9009, facet[].area())
            fprintf(qh, 9010, fp.address, cformat("\n"))
        else:
            fprintf(qh, 9011, fp.address, cformat("0\n"))
    elif format == PRINTcoplanars:
        fprintf(qh, 9012, fp.address, cformat("%d"), Int32(set_size(qh, facet[].coplanarset)))
        for point in facet[].coplanarset:
            fprintf(qh, 9013, fp.address, cformat(" %d"), Int32(pointid(qh, point)))
        fprintf(qh, 9014, fp.address, cformat("\n"))
    elif format == PRINTcentrums:
        printcenter(qh, fp, format, None, facet)
    elif format == PRINTfacets:
        printfacet(qh, fp, facet)
    elif format == PRINTfacets_xridge:
        printfacetheader(qh, fp, facet)
    elif format == PRINTgeom:  # either 2 , 3, or 4-d by qh_printbegin
        if not facet[].normal:
            return
        var color = Array[Float64, 4](fill=0.0)
        printafacet_geom(qh, fp, facet, color)
    elif format == PRINTids:
        fprintf(qh, 9015, fp.address, cformat("%d\n"), Int32(facet_id(facet)))
    elif format == PRINTincidences or format == PRINToff or format == PRINTtriangles:
        if hull_dim(qh) == 3 and format != PRINTtriangles:
            printfacet3vertex(qh, fp, facet, format)
        elif facet[].has(Facet.SIMPLICIAL) or hull_dim(qh) == 2 or format == PRINToff:
            printfacetNvertex_simplicial(qh, fp, facet, format)
        else:
            var id = qh[].printoutvar
            qh[].printoutvar = id + 1
            printfacetNvertex_nonsimplicial(qh, fp, facet, id, format)
    elif format == PRINTinner:
        var innerplane = Float64(0)
        outerinner(qh, facet, None, maybe(innerplane))
        printafacet_norm(qh, fp, facet, facet[].offset - innerplane)
    elif format == PRINTmerges:
        fprintf(qh, 9016, fp.address, cformat("%d\n"), Int32(nummerge(facet)))
    elif format == PRINTnormals:
        printafacet_norm(qh, fp, facet, facet[].offset)
    elif format == PRINTouter:
        var outerplane = Float64(0)
        outerinner(qh, facet, maybe(outerplane), None)
        printafacet_norm(qh, fp, facet, facet[].offset - outerplane)
    elif format == PRINTmathematica or format == PRINTmaple:  # either 2 or 3-d by qh_printbegin
        var notfirst = qh[].printoutvar
        qh[].printoutvar = notfirst + 1
        if hull_dim(qh) == 2:
            printfacet2math(qh, fp, facet, format, notfirst)
        else:
            printfacet3math(qh, fp, facet, format, notfirst)
    elif format == PRINTneighbors:
        fprintf(qh, 9023, fp.address, cformat("%d"), Int32(set_size(qh, facet[].neighbors)))
        for neighbor in facet[].neighbors:
            var value: UInt32
            if visitid(neighbor):
                value = visitid(neighbor) - 1
            else:
                value = UInt32(0) - neighbor[].id
            fprintf(qh, 9024, fp.address, cformat(" %d"), Int32(value))
        fprintf(qh, 9025, fp.address, cformat("\n"))
    elif format == PRINTpointintersect:
        if not qh[].feasible_point:
            fprintf(qh, 6067, ferr(qh).address, cformat("qhull input error (qh_printafacet): option 'Fp' needs qh->feasible_point\n"))
            errexit(qh, qh_ERRinput)
        if facet[].offset > 0:
            printafacet_infinite(qh, fp)
            return
        var point = mem_alloc[Float64](qh, qh[].normal_size)
        var coordp = point
        var normp = facet[].normal
        var feasiblep = qh[].feasible_point
        if facet[].offset < -qh[].MINdenom:
            for _ in range(Int(hull_dim(qh))):
                coordp[] = (normp[] / -facet[].offset) + feasiblep[]
                coordp += 1
                normp += 1
                feasiblep += 1
        else:
            var zerodiv = CBool(False)
            for _ in range(Int(hull_dim(qh))):
                coordp[] = divzero(normp[], facet[].offset,
                                               qh[].MINdenom_1, zerodiv) + feasiblep[]
                coordp += 1
                normp += 1
                feasiblep += 1
                if zerodiv:
                    mem_free(qh, point, qh[].normal_size)
                    printafacet_infinite(qh, fp)
                    return
        printpoint(qh, fp, None, point)
        mem_free(qh, point, qh[].normal_size)
    elif format == PRINTpointnearest:
        if facet[].coplanarset:
            for point in facet[].coplanarset:
                var dist = Float64(0)
                var vertex = nearvertex(qh, facet, point, dist)
                var id = pointid(qh, vertex[].point)
                var id2 = pointid(qh, point)
                fprintf(qh, 9028, fp.address, cformat("%d %d %d %6.16g \n"), Int32(id), Int32(id2), Int32(facet_id(facet)), Float64(dist))
    elif format == PRINTpoints:  # VORONOI only by qh_printbegin
        if qh[].CDDoutput:
            fprintf(qh, 9029, fp.address, cformat("1 "))
        printcenter(qh, fp, format, None, facet)
    elif format == PRINTvertices:
        fprintf(qh, 9030, fp.address, cformat("%d"), Int32(set_size(qh, facet[].vertices)))
        for vertex in facet[].vertices:
            fprintf(qh, 9031, fp.address, cformat(" %d"), Int32(pointid(qh, vertex[].point)))
        fprintf(qh, 9032, fp.address, cformat("\n"))


def printbegin_noformat(qh: Ref[QhT]) raises QhullFailure:
    """LABELnoformat of qh_printbegin."""
    fprintf(qh, 6068, ferr(qh).address, cformat("qhull internal error (qh_printbegin): can not use this format for dimension %d\n"), Int32(hull_dim(qh)))
    errexit(qh, qh_ERRqhull)


@inline(.always)
def commands(qh: Ref[QhT]) -> Tuple[Int64, Int64]:
    """qh->rbox_command, qh->qhull_command as %s arguments."""
    return (Int64(Ref(to=qh[].rbox_command[0]).address), Int64(Ref(to=qh[].qhull_command[0]).address))


def printbegin_coplanars(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], printall: Bool) raises QhullFailure:
    """The facet loop body for qh.PRINTcoplanar and qh.PRINTcentrums in qh_printbegin (qh_PRINTgeom)."""
    if not printall and skipfacet(qh, facet):
        return
    if not facet[].normal:
        return
    if qh[].PRINTcentrums and qh[].PRINTdim <= 3:
        printcentrum(qh, fp, facet, qh[].PRINTcradius)
    if not qh[].PRINTcoplanar:
        return
    for point in facet[].coplanarset:
        printpointvect2(qh, fp, point, facet[].normal, None, qh[].PRINTradius)
    for point in facet[].outsideset:
        printpointvect2(qh, fp, point, facet[].normal, None, qh[].PRINTradius)


def printbegin_point(qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64]) raises QhullFailure:
    """A point of the qh.PRINTdots VECT in qh_printbegin."""
    if qh[].PRINTdim == 4:
        printpoint(qh, fp, None, point)
    else:
        printpoint3(qh, fp, point)


def printbegin_geom(qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """The qh_PRINTgeom case of qh_printbegin."""
    if hull_dim(qh) > 4:  # qh_initqhull_globals also checks
        printbegin_noformat(qh)
        return
    if qh[].VORONOI and hull_dim(qh) > 3:  # PRINTdim == DROPdim == hull_dim-1
        printbegin_noformat(qh)
        return
    if hull_dim(qh) == 2 and (qh[].PRINTridges or qh[].DOintersections):
        fprintf(qh, 7049, ferr(qh).address, cformat("qhull warning: output for ridges and intersections not implemented in 2-d\n"))
    if hull_dim(qh) == 4 and (qh[].PRINTinner or qh[].PRINTouter
                              or (qh[].PRINTdim == 4 and qh[].PRINTcentrums)):
        fprintf(qh, 7050, ferr(qh).address, cformat("qhull warning: output for outer/inner planes and centrums not implemented in 4-d\n"))
    if qh[].PRINTdim == 4 and qh[].PRINTspheres:
        fprintf(qh, 7051, ferr(qh).address, cformat("qhull warning: output for vertices not implemented in 4-d\n"))
    if qh[].PRINTdim == 4 and qh[].DOintersections and qh[].PRINTnoplanes:
        fprintf(qh, 7052, ferr(qh).address, cformat("qhull warning: 'Gnh' generates no output in 4-d\n"))
    var cmd = commands(qh)
    if qh[].PRINTdim == 2:
        fprintf(qh, 9036, fp.address, cformat("{appearance {linewidth 3} LIST # %s | %s\n"), cptr(cmd[0]), cptr(cmd[1]))
    elif qh[].PRINTdim == 3:
        fprintf(qh, 9037, fp.address, cformat("{appearance {+edge -evert linewidth 2} LIST # %s | %s\n"), cptr(cmd[0]), cptr(cmd[1]))
    elif qh[].PRINTdim == 4:
        qh[].visit_id = qh[].visit_id + 1
        var num = Int32(0)
        var facet = facetlist
        while facet and facet[].next:  # get number of ridges to be printed
            printend4geom(qh, None, facet, num, printall)
            facet = facet[].next
        for facet in facets:
            printend4geom(qh, None, facet, num, printall)
        qh[].ridgeoutnum = num
        qh[].printoutvar = 0  # counts number of ridges in output
        fprintf(qh, 9038, fp.address, cformat("LIST # %s | %s\n"), cptr(cmd[0]), cptr(cmd[1]))
    if qh[].PRINTdots:
        qh[].printoutnum = qh[].printoutnum + 1
        var num = qh[].num_points + set_size(qh, qh[].other_points)
        if qh[].DELAUNAY and qh[].ATinfinity:
            num -= 1
        if qh[].PRINTdim == 4:
            fprintf(qh, 9039, fp.address, cformat("4VECT %d %d 1\n"), Int32(num), Int32(num))
        else:
            fprintf(qh, 9040, fp.address, cformat("VECT %d %d 1\n"), Int32(num), Int32(num))
        var i = num
        while i > 0:
            i -= 1
            if i % 20 == 0:
                fprintf(qh, 9041, fp.address, cformat("\n"))
            fprintf(qh, 9042, fp.address, cformat("1 "))
        fprintf(qh, 9043, fp.address, cformat("# 1 point per line\n1 "))
        i = num - 1
        while i > 0:  # num at least 3 for D2
            i -= 1
            if i % 20 == 0:
                fprintf(qh, 9044, fp.address, cformat("\n"))
            fprintf(qh, 9045, fp.address, cformat("0 "))
        fprintf(qh, 9046, fp.address, cformat("# 1 color for all\n"))
        var point = qh[].first_point
        var pointtemp = point + Int(hull_dim(qh)) * Int(qh[].num_points)
        while point < pointtemp:
            if (not qh[].DELAUNAY or not qh[].ATinfinity
                    or pointid(qh, point) != Int64(qh[].num_points - 1)):
                printbegin_point(qh, fp, point)
            point += Int(hull_dim(qh))
        for point in qh[].other_points:
            printbegin_point(qh, fp, point)
        fprintf(qh, 9047, fp.address, cformat("0 1 1 1  # color of points\n"))
    if qh[].PRINTdim == 4 and not qh[].PRINTnoplanes:
        # 4dview loads up multiple 4OFF objects slowly
        fprintf(qh, 9048, fp.address, cformat("4OFF %d %d 1\n"), Int32(3 * qh[].ridgeoutnum), Int32(qh[].ridgeoutnum))
    qh[].PRINTcradius = 2 * qh[].DISTround  # include test DISTround
    if qh[].PREmerge:
        qh[].PRINTcradius = fmax_(qh[].PRINTcradius,
                                           qh[].premerge_centrum + qh[].DISTround)
    elif qh[].POSTmerge:
        qh[].PRINTcradius = fmax_(qh[].PRINTcradius,
                                           qh[].postmerge_centrum + qh[].DISTround)
    qh[].PRINTradius = qh[].PRINTcradius
    if qh[].PRINTspheres or qh[].PRINTcoplanar:
        qh[].PRINTradius = fmax_(qh[].PRINTradius, qh[].MAXabs_coord * MINradius)
    if qh[].premerge_cos < REALmax / 2:
        qh[].PRINTradius = fmax_(qh[].PRINTradius,
                                          (1 - qh[].premerge_cos) * qh[].MAXabs_coord)
    elif not qh[].PREmerge and qh[].POSTmerge and qh[].postmerge_cos < REALmax / 2:
        qh[].PRINTradius = fmax_(qh[].PRINTradius,
                                          (1 - qh[].postmerge_cos) * qh[].MAXabs_coord)
    qh[].PRINTradius = fmax_(qh[].PRINTradius, qh[].MINvisible)
    if qh[].JOGGLEmax < REALmax / 2:
        qh[].PRINTradius = qh[].PRINTradius + qh[].JOGGLEmax * sqrt(Float64(hull_dim(qh)))
    if qh[].PRINTdim != 4 and (qh[].PRINTcoplanar or qh[].PRINTspheres
                                      or qh[].PRINTcentrums):
        var vertices = facetvertices(qh, facetlist, facets, printall)
        if qh[].PRINTspheres and qh[].PRINTdim <= 3:
            printspheres(qh, fp, vertices, qh[].PRINTradius)
        if qh[].PRINTcoplanar or qh[].PRINTcentrums:
            qh[].firstcentrum = True
            if qh[].PRINTcoplanar and not qh[].PRINTspheres:
                for vertex in vertices:
                    printpointvect2(qh, fp, vertex[].point, None, qh[].interior_point,
                                    qh[].PRINTradius)
            var facet = facetlist
            while facet and facet[].next:
                printbegin_coplanars(qh, fp, facet, printall)
                facet = facet[].next
            for facet in facets:
                printbegin_coplanars(qh, fp, facet, printall)
        set_tempfree(qh, vertices)
    qh[].visit_id = qh[].visit_id + 1  # for printing hyperplane intersections


def printbegin(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printbegin: print header for all output formats."""
    var numfacets = Int32(0)
    var numsimplicial = Int32(0)
    var totneighbors = Int32(0)
    var numridges = Int32(0)
    var numcoplanars = Int32(0)
    var numtricoplanars = Int32(0)
    qh[].printoutnum = 0
    countfacets(qh, facetlist, facets, printall, numfacets, numsimplicial, totneighbors,
                numridges, numcoplanars, numtricoplanars)
    var cmd = commands(qh)
    if format == PRINTnone:
        pass
    elif format == PRINTarea:
        fprintf(qh, 9033, fp.address, cformat("%d\n"), Int32(numfacets))
    elif format == PRINTcoplanars:
        fprintf(qh, 9034, fp.address, cformat("%d\n"), Int32(numfacets))
    elif format == PRINTcentrums:
        if qh[].CENTERtype == AS_NONE:
            clearcenters(qh, AS_CENTRUM)
        fprintf(qh, 9035, fp.address, cformat("%d\n%d\n"), Int32(hull_dim(qh)), Int32(numfacets))
    elif format == PRINTfacets or format == PRINTfacets_xridge:
        if facetlist:
            printvertexlist(qh, fp, cstr("Vertices and facets:\n"), facetlist, facets, printall)
    elif format == PRINTgeom:
        printbegin_geom(qh, fp, facetlist, facets, printall)
    elif format == PRINTids:
        fprintf(qh, 9049, fp.address, cformat("%d\n"), Int32(numfacets))
    elif format == PRINTincidences:
        if qh[].VORONOI and qh[].PRINTprecision:
            fprintf(qh, 7053, ferr(qh).address, cformat("qhull warning: input sites of Delaunay regions (option 'i').  Use option 'p' or 'o' for Voronoi centers.  Disable warning with option 'Pp'\n"))
        qh[].printoutvar = Int32(qh[].vertex_id)  # centrum id for 4-d+, non-simplicial facets
        if hull_dim(qh) <= 3:
            fprintf(qh, 9050, fp.address, cformat("%d\n"), Int32(numfacets))
        else:
            fprintf(qh, 9051, fp.address, cformat("%d\n"), Int32(numsimplicial + numridges))
    elif format == PRINTinner or format == PRINTnormals or format == PRINTouter:
        if qh[].CDDoutput:
            fprintf(qh, 9052, fp.address, cformat("%s | %s\nbegin\n    %d %d real\n"), cptr(cmd[0]), cptr(cmd[1]), Int32(numfacets), Int32(hull_dim(qh) + 1))
        else:
            fprintf(qh, 9053, fp.address, cformat("%d\n%d\n"), Int32(hull_dim(qh) + 1), Int32(numfacets))
    elif format == PRINTmathematica or format == PRINTmaple:
        if hull_dim(qh) > 3:  # qh_initbuffers also checks
            printbegin_noformat(qh)
            return
        if qh[].VORONOI:
            fprintf(qh, 7054, ferr(qh).address, cformat("qhull warning: output is the Delaunay triangulation\n"))
        if format == PRINTmaple:
            if hull_dim(qh) == 2:
                fprintf(qh, 9054, fp.address, cformat("PLOT(CURVES(\n"))
            else:
                fprintf(qh, 9055, fp.address, cformat("PLOT3D(POLYGONS(\n"))
        else:
            fprintf(qh, 9056, fp.address, cformat("{\n"))
        qh[].printoutvar = 0  # counts number of facets for notfirst
    elif format == PRINTmerges:
        fprintf(qh, 9057, fp.address, cformat("%d\n"), Int32(numfacets))
    elif format == PRINTpointintersect:
        fprintf(qh, 9058, fp.address, cformat("%d\n%d\n"), Int32(hull_dim(qh)), Int32(numfacets))
    elif format == PRINTneighbors:
        fprintf(qh, 9059, fp.address, cformat("%d\n"), Int32(numfacets))
    elif format == PRINToff or format == PRINTtriangles:
        if qh[].VORONOI:
            printbegin_noformat(qh)
            return
        var num = hull_dim(qh)
        if format == PRINToff or hull_dim(qh) == 2:
            fprintf(qh, 9060, fp.address, cformat("%d\n%d %d %d\n"), Int32(num), Int32(qh[].num_points + set_size(qh, qh[].other_points)), Int32(numfacets), Int32(totneighbors / 2))
        else:  # qh_PRINTtriangles
            qh[].printoutvar = qh[].num_points + set_size(qh, qh[].other_points)  # first centrum
            if qh[].DELAUNAY:
                num -= 1  # drop last dimension
            fprintf(qh, 9061, fp.address, cformat("%d\n%d %d %d\n"), Int32(num), Int32(qh[].printoutvar + numfacets - numsimplicial), Int32(numsimplicial + numridges), Int32(totneighbors / 2))
        var point = qh[].first_point
        var pointtemp = point + Int(hull_dim(qh)) * Int(qh[].num_points)
        while point < pointtemp:
            printpointid(qh, fout(qh), None, num, point, IDunknown)
            point += Int(hull_dim(qh))
        for point in qh[].other_points:
            printpointid(qh, fout(qh), None, num, point, IDunknown)
        if format == PRINTtriangles and hull_dim(qh) > 2:
            var facet = qh[].facet_list
            while facet and facet[].next:
                if not facet[].has(Facet.SIMPLICIAL) and visitid(facet):
                    printcenter(qh, fout(qh), format, None, facet)
                facet = facet[].next
    elif format == PRINTpointnearest:
        fprintf(qh, 9062, fp.address, cformat("%d\n"), Int32(numcoplanars))
    elif format == PRINTpoints:
        if not qh[].VORONOI:
            printbegin_noformat(qh)
            return
        if qh[].CDDoutput:
            fprintf(qh, 9063, fp.address, cformat("%s | %s\nbegin\n%d %d real\n"), cptr(cmd[0]), cptr(cmd[1]), Int32(numfacets), Int32(hull_dim(qh)))
        else:
            fprintf(qh, 9064, fp.address, cformat("%d\n%d\n"), Int32(hull_dim(qh) - 1), Int32(numfacets))
    elif format == PRINTvertices:
        fprintf(qh, 9065, fp.address, cformat("%d\n"), Int32(numfacets))
    else:  # qh_PRINTsummary, default
        printbegin_noformat(qh)


def printcenter(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, string: Ref[UInt8], facet: Ref[Facet]) raises QhullFailure:
    """qh_printcenter: print facet->center as centrum or Voronoi center."""
    var num: Int32
    if qh[].CENTERtype != AS_VORONOI and qh[].CENTERtype != AS_CENTRUM:
        return
    if string:
        fprintf(qh, 9066, fp.address, cformat("%s"), string.address)
    if qh[].CENTERtype == AS_VORONOI:
        num = hull_dim(qh) - 1
        if not facet[].normal or not facet[].has(Facet.UPPERDELAUNAY) or not qh[].ATinfinity:
            if not facet[].center:
                facet[].center = facetcenter(qh, facet[].vertices)
            for k in range(Int(num)):
                real_1(qh, fp, 9067, facet[].center[k])
        else:
            for _ in range(Int(num)):
                real_1(qh, fp, 9068, qh_INFINITE)
    else:  # qh.CENTERtype == qh_AScentrum
        num = hull_dim(qh)
        if format == PRINTtriangles and qh[].DELAUNAY:
            num -= 1
        if not facet[].center:
            facet[].center = getcentrum(qh, facet)
        for k in range(Int(num)):
            real_1(qh, fp, 9069, facet[].center[k])
    if format == PRINTgeom and num == 2:
        fprintf(qh, 9070, fp.address, cformat(" 0\n"))
    else:
        fprintf(qh, 9071, fp.address, cformat("\n"))


def printcentrum(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], radius: Float64) raises QhullFailure:
    """qh_printcentrum: print centrum of facet as a Geomview 3-d object."""
    var buf = Array[Float64, 15](fill=0.0)
    printcentrum_impl(qh, fp, facet, radius, buf)


@inline(.never)
def printcentrum_impl(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], radius: Float64, mut buf: Array[Float64, 15]) raises QhullFailure:
    var centrum: Ref[Float64]
    var tempcentrum = False
    var xaxis = Ref(to=buf[0])  # xaxis[4], yaxis[4], normal[4], green[3]
    var yaxis = xaxis + 4
    var normal = xaxis + 8
    var green = xaxis + 12
    green[1] = 1  # {0, 1, 0}
    var dist: Float64
    if qh[].CENTERtype == AS_CENTRUM:
        if not facet[].center:
            facet[].center = getcentrum(qh, facet)
        centrum = facet[].center
    else:
        centrum = getcentrum(qh, facet)
        tempcentrum = True
    fprintf(qh, 9072, fp.address, cformat("{appearance {-normal -edge normscale 0} "))
    if qh[].firstcentrum:
        qh[].firstcentrum = False
        fprintf(qh, 9073, fp.address, cformat("{INST geom { define centrum CQUAD  # f%d\n\
-0.3 -0.3 0.0001     0 0 1 1\n\
 0.3 -0.3 0.0001     0 0 1 1\n\
 0.3  0.3 0.0001     0 0 1 1\n\
-0.3  0.3 0.0001     0 0 1 1 } transform { \n"), Int32(facet_id(facet)))
    else:
        fprintf(qh, 9074, fp.address, cformat("{INST geom { : centrum } transform { # f%d\n"), Int32(facet_id(facet)))
    var apex = facet[].vertices[0]
    dist = distplane_value(qh, apex[].point, facet)
    var projpt = projectpoint(qh, apex[].point, facet, dist)
    var k = Int(hull_dim(qh))
    while k > 0:
        k -= 1
        xaxis[k] = projpt[k] - centrum[k]
        normal[k] = facet[].normal[k]
    if hull_dim(qh) == 2:
        xaxis[2] = 0
        normal[2] = 0
    elif hull_dim(qh) == 4:
        projectdim3(qh, xaxis, xaxis)
        projectdim3(qh, normal, normal)
        normalize2(qh, normal, qh[].PRINTdim, True, None, None)
    crossproduct(3, xaxis, normal, yaxis)
    fprintf(qh, 9075, fp.address, cformat("%8.4g %8.4g %8.4g 0\n"), Float64(xaxis[0]), Float64(xaxis[1]), Float64(xaxis[2]))
    fprintf(qh, 9076, fp.address, cformat("%8.4g %8.4g %8.4g 0\n"), Float64(yaxis[0]), Float64(yaxis[1]), Float64(yaxis[2]))
    fprintf(qh, 9077, fp.address, cformat("%8.4g %8.4g %8.4g 0\n"), Float64(normal[0]), Float64(normal[1]), Float64(normal[2]))
    printpoint3(qh, fp, centrum)
    fprintf(qh, 9078, fp.address, cformat("1 }}}\n"))
    mem_free(qh, projpt, qh[].normal_size)
    printpointvect(qh, fp, centrum, facet[].normal, None, radius, green)
    if tempcentrum:
        mem_free(qh, centrum, qh[].normal_size)


def printend(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printend: print trailer for all output formats."""
    if not qh[].printoutnum:
        fprintf(qh, 7055, ferr(qh).address, cformat("qhull warning: no facets printed\n"))
    if format == PRINTgeom:
        if hull_dim(qh) == 4 and qh[].DROPdim < 0 and not qh[].PRINTnoplanes:
            qh[].visit_id = qh[].visit_id + 1
            var num = Int32(0)
            var facet = facetlist
            while facet and facet[].next:
                printend4geom(qh, fp, facet, num, printall)
                facet = facet[].next
            for facet in facets:
                printend4geom(qh, fp, facet, num, printall)
            if num != qh[].ridgeoutnum or qh[].printoutvar != qh[].ridgeoutnum:
                fprintf(qh, 6069, ferr(qh).address, cformat("qhull internal error (qh_printend): number of ridges %d != number printed %d and at end %d\n"), Int32(qh[].ridgeoutnum), Int32(qh[].printoutvar), Int32(num))
                errexit(qh, qh_ERRqhull)
        else:
            fprintf(qh, 9079, fp.address, cformat("}\n"))
    elif format == PRINTinner or format == PRINTnormals or format == PRINTouter:
        if qh[].CDDoutput:
            fprintf(qh, 9080, fp.address, cformat("end\n"))
    elif format == PRINTmaple:
        fprintf(qh, 9081, fp.address, cformat("));\n"))
    elif format == PRINTmathematica:
        fprintf(qh, 9082, fp.address, cformat("}\n"))
    elif format == PRINTpoints:
        if qh[].CDDoutput:
            fprintf(qh, 9083, fp.address, cformat("end\n"))


def printend4geom(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], mut nump: Int32, printall: Bool) raises QhullFailure:
    """qh_printend4geom: helper for qh_printbegin/printend: count or print the 4-d Geomview ridges of facet."""
    var color = Array[Float64, 3](fill=0.0)
    var num = nump
    if not printall and skipfacet(qh, facet):
        return
    if qh[].PRINTnoplanes or (facet[].has(Facet.VISIBLE) and qh[].NEWfacets):
        return
    if not facet[].normal:
        return
    if fp:
        for i in range(3):
            var c = (facet[].normal[i] + 1.0) / 2.0
            if c < -1.0:
                c = -1.0
            if c > 1.0:
                c = 1.0
            color[i] = c
    facet[].visitid = qh[].visit_id
    if facet[].has(Facet.SIMPLICIAL):
        for neighbor in facet[].neighbors:
            if visitid(neighbor) != qh[].visit_id:
                if fp:
                    fprintf(qh, 9084, fp.address, cformat("3 %d %d %d %8.4g %8.4g %8.4g 1 # f%d f%d\n"), Int32(3 * num), Int32(3 * num + 1), Int32(3 * num + 2), Float64(color[0]), Float64(color[1]), Float64(color[2]), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
                num += 1
    else:
        for ridge in facet[].ridges:
            var neighbor = otherfacet_(ridge, facet)
            if visitid(neighbor) != qh[].visit_id:
                if fp:
                    fprintf(qh, 9085, fp.address, cformat("3 %d %d %d %8.4g %8.4g %8.4g 1 #r%d f%d f%d\n"), Int32(3 * num), Int32(3 * num + 1), Int32(3 * num + 2), Float64(color[0]), Float64(color[1]), Float64(color[2]), Int32(ridge_id(ridge)), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
                num += 1
    nump = num


def printextremes(qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printextremes: print the point ids of the vertices of facetlist and facets."""
    var numpoints: Int32 = 0
    var allpoints = qh[].num_points + set_size(qh, qh[].other_points)
    var points = set_temp[Float64](qh, allpoints)
    set_zero(qh, points, 0, allpoints)
    var vertices = facetvertices(qh, facetlist, facets, printall)
    for vertex in vertices:
        var id = Int32(pointid(qh, vertex[].point))
        if id >= 0:
            points[Int(id)] = vertex[].point
            numpoints += 1
    set_tempfree(qh, vertices)
    fprintf(qh, 9086, fp.address, cformat("%d\n"), Int32(numpoints))
    var point_n = set_size(qh, points)
    for point_i in range(Int(point_n)):
        if points[Int(Int32(point_i))]:
            fprintf(qh, 9087, fp.address, cformat("%d\n"), Int32(point_i))
    set_tempfree(qh, points)


def printextremes_2d(qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printextremes_2d: print the point ids of the 2-d convex hull in counter-clockwise order."""
    var numfacets = Int32(0)
    var numsimplicial = Int32(0)
    var totneighbors = Int32(0)
    var numridges = Int32(0)
    var numcoplanars = Int32(0)
    var numtricoplanars = Int32(0)
    countfacets(qh, facetlist, facets, printall, numfacets, numsimplicial, totneighbors,
                numridges, numcoplanars, numtricoplanars)  # marks qh->visit_id
    var vertices = facetvertices(qh, facetlist, facets, printall)
    fprintf(qh, 9088, fp.address, cformat("%d\n"), Int32(set_size(qh, vertices)))
    set_tempfree(qh, vertices)
    if not numfacets:
        return
    var facet: Ref[Facet]
    if facetlist:
        facet = facetlist
    else:
        facet = facets[0]
    var startfacet = facet
    qh[].vertex_visit = qh[].vertex_visit + 1
    qh[].visit_id = qh[].visit_id + 1
    while True:
        var vertexA: Ref[Vertex]
        var vertexB: Ref[Vertex]
        var nextfacet: Ref[Facet]
        if facet[].has(Facet.TOPORIENT) != ORIENTclock:
            vertexA = facet[].vertices[0]
            vertexB = facet[].vertices[1]
            nextfacet = facet[].neighbors[0]
        else:
            vertexA = facet[].vertices[1]
            vertexB = facet[].vertices[0]
            nextfacet = facet[].neighbors[1]
        if visitid(facet) == qh[].visit_id:
            fprintf(qh, 6218, ferr(qh).address, cformat("qhull internal error (qh_printextremes_2d): loop in facet list.  facet %d nextfacet %d\n"), Int32(facet_id(facet)), Int32(facet_id(nextfacet)))
            errexit2(qh, qh_ERRqhull, facet, nextfacet)
        if visitid(facet):
            if vertexA[].visitid != qh[].vertex_visit:
                vertexA[].visitid = qh[].vertex_visit
                fprintf(qh, 9089, fp.address, cformat("%d\n"), Int32(pointid(qh, vertexA[].point)))
            if vertexB[].visitid != qh[].vertex_visit:
                vertexB[].visitid = qh[].vertex_visit
                fprintf(qh, 9090, fp.address, cformat("%d\n"), Int32(pointid(qh, vertexB[].point)))
        facet[].visitid = qh[].visit_id
        facet = nextfacet
        if not (facet and facet != startfacet):
            break


def printextremes_d(qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printextremes_d: print the point ids of the vertices of upper and lower Delaunay facets."""
    var numpoints: Int32 = 0
    var vertices = facetvertices(qh, facetlist, facets, printall)
    vertexneighbors(qh)
    for vertex in vertices:
        var upperseen = False
        var lowerseen = False
        for neighbor in vertex[].neighbors:
            if neighbor[].has(Facet.UPPERDELAUNAY):
                upperseen = True
            else:
                lowerseen = True
        if upperseen and lowerseen:
            vertex[].put(Vertex.SEEN, True)
            numpoints += 1
        else:
            vertex[].put(Vertex.SEEN, False)
    fprintf(qh, 9091, fp.address, cformat("%d\n"), Int32(numpoints))
    for vertex in vertices:
        if vertex[].has(Vertex.SEEN):
            fprintf(qh, 9092, fp.address, cformat("%d\n"), Int32(pointid(qh, vertex[].point)))
    set_tempfree(qh, vertices)


def printfacet(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet]) raises QhullFailure:
    """qh_printfacet: prints all fields of a facet to fp."""
    printfacetheader(qh, fp, facet)
    if facet[].ridges:
        printfacetridges(qh, fp, facet)


def printfacet2geom(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]) raises QhullFailure:
    """qh_printfacet2geom: print facet as part of a 2-d VECT for Geomview."""
    var point0 = Ref[Float64]()
    var point1 = Ref[Float64]()
    var mindist = Float64(0)
    var innerplane = Float64(0)
    var outerplane = Float64(0)
    facet2point(qh, facet, point0, point1, mindist)
    geomplanes(qh, facet, outerplane, innerplane)
    if qh[].PRINTouter or (not qh[].PRINTnoplanes and not qh[].PRINTinner):
        printfacet2geom_points(qh, fp, point0, point1, facet, outerplane, color)
    if qh[].PRINTinner or (not qh[].PRINTnoplanes and not qh[].PRINTouter
                                  and outerplane - innerplane > 2 * qh[].MAXabs_coord * GEOMepsilon):
        var k = 3
        while k > 0:
            k -= 1
            color[k] = 1.0 - color[k]
        printfacet2geom_points(qh, fp, point0, point1, facet, innerplane, color)
    mem_free(qh, point1, qh[].normal_size)
    mem_free(qh, point0, qh[].normal_size)


def printfacet2geom_points(qh: Ref[QhT], fp: Ref[NoneType], point1: Ref[Float64], point2: Ref[Float64], facet: Ref[Facet], offset: Float64,
                           color: Ref[Float64]) raises QhullFailure:
    """qh_printfacet2geom_points: prints a 2-d facet as a VECT with 2 points at some offset."""
    var p1 = point1
    var p2 = point2
    fprintf(qh, 9093, fp.address, cformat("VECT 1 2 1 2 1 # f%d\n"), Int32(facet_id(facet)))
    if offset != 0.0:
        p1 = projectpoint(qh, p1, facet, -offset)
        p2 = projectpoint(qh, p2, facet, -offset)
    fprintf(qh, 9094, fp.address, cformat("%8.4g %8.4g %8.4g\n%8.4g %8.4g %8.4g\n"), Float64(p1[0]), Float64(p1[1]), Float64(0.0), Float64(p2[0]), Float64(p2[1]), Float64(0.0))
    if offset != 0.0:
        mem_free(qh, p1, qh[].normal_size)
        mem_free(qh, p2, qh[].normal_size)
    fprintf(qh, 9095, fp.address, cformat("%8.4g %8.4g %8.4g 1.0\n"), Float64(color[0]), Float64(color[1]), Float64(color[2]))


def reverse12_at(set: Set[Vertex], i: Int) -> Ref[Vertex]:
    """FOREACHsetelementreverse12_: the i-th element in the order 1, 0, 2, 3, ..."""
    if i == 0:
        return set[1]
    if i == 1:
        return set[0]
    return set[i]


def printfacet2math(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], format: Int32, notfirst: Int32) raises QhullFailure:
    """qh_printfacet2math: print 2-d Maple or Mathematica output for a facet."""
    var point0 = Ref[Float64]()
    var point1 = Ref[Float64]()
    var mindist = Float64(0)
    facet2point(qh, facet, point0, point1, mindist)
    if notfirst:
        fprintf(qh, 9096, fp.address, cformat(","))
    var values: Array[Float64, 4] = [point0[0], point0[1], point1[0], point1[1]]
    if format == PRINTmaple:
        fprintf(qh, 9097, fp.address, cformat("[[%16.8f, %16.8f], [%16.8f, %16.8f]]\n"), Float64(values[0]), Float64(values[1]), Float64(values[2]), Float64(values[3]))
    else:
        fprintf(qh, 9097, fp.address, cformat("Line[{{%16.8f, %16.8f}, {%16.8f, %16.8f}}]\n"), Float64(values[0]), Float64(values[1]), Float64(values[2]), Float64(values[3]))
    mem_free(qh, point1, qh[].normal_size)
    mem_free(qh, point0, qh[].normal_size)


def printfacet3geom_nonsimplicial(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]) raises QhullFailure:
    """qh_printfacet3geom_nonsimplicial: print Geomview OFF for a 3-d nonsimplicial facet."""
    var buf = Array[Float64, 6](fill=0.0)
    printfacet3geom_nonsimplicial_impl(qh, fp, facet, color, buf)


@inline(.never)
def printfacet3geom_nonsimplicial_impl(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64], mut buf: Array[Float64, 6]) raises QhullFailure:
    var outerplane = Float64(0)
    var innerplane = Float64(0)
    var dist: Float64
    var black = Ref(to=buf[0])  # black[3], green[3]
    var green = black + 3
    green[1] = 1.0
    geomplanes(qh, facet, outerplane, innerplane)
    var vertices = facet3vertex(qh, facet)  # oriented
    var cntvertices = set_size(qh, vertices)
    var projectedpoints = set_temp[Float64](qh, cntvertices)
    for vertex in vertices:
        zinc_(qh, Zdistio)
        dist = distplane_value(qh, vertex[].point, facet)
        var projpt = projectpoint(qh, vertex[].point, facet, dist)
        set_append(qh, projectedpoints, projpt)
    if qh[].PRINTouter or (not qh[].PRINTnoplanes and not qh[].PRINTinner):
        printfacet3geom_points(qh, fp, projectedpoints, facet, outerplane, color)
    if qh[].PRINTinner or (not qh[].PRINTnoplanes and not qh[].PRINTouter
                                  and outerplane - innerplane > 2 * qh[].MAXabs_coord * GEOMepsilon):
        var k = 3
        while k > 0:
            k -= 1
            color[k] = 1.0 - color[k]
        printfacet3geom_points(qh, fp, projectedpoints, facet, innerplane, color)
    for point in projectedpoints:
        mem_free(qh, point, qh[].normal_size)
    set_tempfree(qh, projectedpoints)
    set_tempfree(qh, vertices)
    if (qh[].DOintersections or qh[].PRINTridges) and (
            not facet[].has(Facet.VISIBLE) or not qh[].NEWfacets):
        facet[].visitid = qh[].visit_id
        for ridge in facet[].ridges:
            var neighbor = otherfacet_(ridge, facet)
            if visitid(neighbor) != qh[].visit_id:
                if qh[].DOintersections:
                    printhyperplaneintersection(qh, fp, facet, neighbor, ridge[].vertices, black)
                if qh[].PRINTridges:
                    var vertexA = ridge[].vertices[0]
                    var vertexB = ridge[].vertices[1]
                    printline3geom(qh, fp, vertexA[].point, vertexB[].point, green)


def printfacet3geom_points(qh: Ref[QhT], fp: Ref[NoneType], points: Set[Float64], facet: Ref[Facet], offset: Float64, color: Ref[Float64]) raises QhullFailure:
    """qh_printfacet3geom_points: print a set of points (projected to offset) as a Geomview OFF polygon."""
    var n = set_size(qh, points)
    var printpoints = points
    fprintf(qh, 9098, fp.address, cformat("{ OFF %d 1 1 # f%d\n"), Int32(n), Int32(facet_id(facet)))
    if offset != 0.0:
        printpoints = set_temp[Float64](qh, n)
        for point in points:
            set_append(qh, printpoints, projectpoint(qh, point, facet, -offset))
    for point in printpoints:
        for k in range(Int(hull_dim(qh))):
            if k == Int(qh[].DROPdim):
                fprintf(qh, 9099, fp.address, cformat("0 "))
            else:
                fprintf(qh, 9100, fp.address, cformat("%8.4g "), Float64(point[k]))
        if printpoints != points:
            mem_free(qh, point, qh[].normal_size)
        fprintf(qh, 9101, fp.address, cformat("\n"))
    if printpoints != points:
        set_tempfree(qh, printpoints)
    fprintf(qh, 9102, fp.address, cformat("%d "), Int32(n))
    for i in range(Int(n)):
        fprintf(qh, 9103, fp.address, cformat("%d "), Int32(i))
    fprintf(qh, 9104, fp.address, cformat("%8.4g %8.4g %8.4g 1.0 }\n"), Float64(color[0]), Float64(color[1]), Float64(color[2]))


def printfacet3geom_simplicial(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]) raises QhullFailure:
    """qh_printfacet3geom_simplicial: print Geomview OFF for a 3-d simplicial facet."""
    var buf = Array[Float64, 6](fill=0.0)
    printfacet3geom_simplicial_impl(qh, fp, facet, color, buf)


@inline(.never)
def printfacet3geom_simplicial_impl(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64], mut buf: Array[Float64, 6]) raises QhullFailure:
    var outerplane = Float64(0)
    var innerplane = Float64(0)
    var black = Ref(to=buf[0])  # black[3], green[3]
    var green = black + 3
    green[1] = 1.0
    geomplanes(qh, facet, outerplane, innerplane)
    var vertices = facet3vertex(qh, facet)
    var points = set_temp[Float64](qh, qh[].TEMPsize)
    for vertex in vertices:
        set_append(qh, points, vertex[].point)
    if qh[].PRINTouter or (not qh[].PRINTnoplanes and not qh[].PRINTinner):
        printfacet3geom_points(qh, fp, points, facet, outerplane, color)
    if qh[].PRINTinner or (not qh[].PRINTnoplanes and not qh[].PRINTouter
                                  and outerplane - innerplane > 2 * qh[].MAXabs_coord * GEOMepsilon):
        var k = 3
        while k > 0:
            k -= 1
            color[k] = 1.0 - color[k]
        printfacet3geom_points(qh, fp, points, facet, innerplane, color)
    set_tempfree(qh, points)
    set_tempfree(qh, vertices)
    if (qh[].DOintersections or qh[].PRINTridges) and (
            not facet[].has(Facet.VISIBLE) or not qh[].NEWfacets):
        facet[].visitid = qh[].visit_id
        var neighborp = facet[].neighbors.first()
        while neighborp[]:
            var neighbor = neighborp[]
            neighborp += 1
            if visitid(neighbor) != qh[].visit_id:
                var ridgevertices = set_new_delnthsorted(
                    qh, facet[].vertices, hull_dim(qh), set_index_(facet[].neighbors, neighborp), 0)
                if qh[].DOintersections:
                    printhyperplaneintersection(qh, fp, facet, neighbor, ridgevertices, black)
                if qh[].PRINTridges:
                    var vertexA = ridgevertices[0]
                    var vertexB = ridgevertices[1]
                    printline3geom(qh, fp, vertexA[].point, vertexB[].point, green)
                set_free(qh, ridgevertices)


def printfacet3math(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], format: Int32, notfirst: Int32) raises QhullFailure:
    """qh_printfacet3math: print 3-d Maple or Mathematica output for a facet."""
    var firstpoint = True
    var dist: Float64
    if notfirst:
        fprintf(qh, 9105, fp.address, cformat(",\n"))
    var vertices = facet3vertex(qh, facet)
    var points = set_temp[Float64](qh, set_size(qh, vertices))
    for vertex in vertices:
        zinc_(qh, Zdistio)
        dist = distplane_value(qh, vertex[].point, facet)
        var point = projectpoint(qh, vertex[].point, facet, dist)
        set_append(qh, points, point)
    var maple = format == PRINTmaple
    if maple:
        fprintf(qh, 9106, fp.address, cformat("["))
    else:
        fprintf(qh, 9107, fp.address, cformat("Polygon[{"))
    for point in points:
        if firstpoint:
            firstpoint = False
        else:
            fprintf(qh, 9108, fp.address, cformat(",\n"))
        var values: Array[Float64, 3] = [point[0], point[1], point[2]]
        if maple:
            fprintf(qh, 9109, fp.address, cformat("[%16.8f, %16.8f, %16.8f]"), Float64(values[0]), Float64(values[1]), Float64(values[2]))
        else:
            fprintf(qh, 9109, fp.address, cformat("{%16.8f, %16.8f, %16.8f}"), Float64(values[0]), Float64(values[1]), Float64(values[2]))
    for point in points:
        mem_free(qh, point, qh[].normal_size)
    set_tempfree(qh, points)
    set_tempfree(qh, vertices)
    if maple:
        fprintf(qh, 9110, fp.address, cformat("]"))
    else:
        fprintf(qh, 9110, fp.address, cformat("}]"))


def printfacet3vertex(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], format: Int32) raises QhullFailure:
    """qh_printfacet3vertex: print the oriented vertices of a 3-d facet."""
    var vertices = facet3vertex(qh, facet)
    if format == PRINToff:
        fprintf(qh, 9111, fp.address, cformat("%d "), Int32(set_size(qh, vertices)))
    for vertex in vertices:
        fprintf(qh, 9112, fp.address, cformat("%d "), Int32(pointid(qh, vertex[].point)))
    fprintf(qh, 9113, fp.address, cformat("\n"))
    set_tempfree(qh, vertices)


def printfacet4geom_nonsimplicial(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]) raises QhullFailure:
    """qh_printfacet4geom_nonsimplicial: print the ridges of a 4-d nonsimplicial facet for Geomview."""
    var dist: Float64
    facet[].visitid = qh[].visit_id
    if qh[].PRINTnoplanes or (facet[].has(Facet.VISIBLE) and qh[].NEWfacets):
        return
    for ridge in facet[].ridges:
        var neighbor = otherfacet_(ridge, facet)
        if visitid(neighbor) == qh[].visit_id:
            continue
        if qh[].PRINTtransparent and not neighbor[].has(Facet.GOOD):
            continue
        if qh[].DOintersections:
            printhyperplaneintersection(qh, fp, facet, neighbor, ridge[].vertices, color)
        else:
            if qh[].DROPdim >= 0:
                fprintf(qh, 9114, fp.address, cformat("OFF 3 1 1 # f%d\n"), Int32(facet_id(facet)))
            else:
                qh[].printoutvar = qh[].printoutvar + 1
                fprintf(qh, 9115, fp.address, cformat("# r%d between f%d f%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            for vertex in ridge[].vertices:
                zinc_(qh, Zdistio)
                dist = distplane_value(qh, vertex[].point, facet)
                var point = projectpoint(qh, vertex[].point, facet, dist)
                for k in range(Int(hull_dim(qh))):
                    if k != Int(qh[].DROPdim):
                        fprintf(qh, 9116, fp.address, cformat("%8.4g "), Float64(point[k]))
                fprintf(qh, 9117, fp.address, cformat("\n"))
                mem_free(qh, point, qh[].normal_size)
            if qh[].DROPdim >= 0:
                fprintf(qh, 9118, fp.address, cformat("3 0 1 2 %8.4g %8.4g %8.4g\n"), Float64(color[0]), Float64(color[1]), Float64(color[2]))


def printfacet4geom_simplicial(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], color: Ref[Float64]) raises QhullFailure:
    """qh_printfacet4geom_simplicial: print the ridges of a 4-d simplicial facet for Geomview."""
    facet[].visitid = qh[].visit_id
    if qh[].PRINTnoplanes or (facet[].has(Facet.VISIBLE) and qh[].NEWfacets):
        return
    var neighborp = facet[].neighbors.first()
    while neighborp[]:
        var neighbor = neighborp[]
        neighborp += 1
        if visitid(neighbor) == qh[].visit_id:
            continue
        if qh[].PRINTtransparent and not neighbor[].has(Facet.GOOD):
            continue
        var vertices = set_new_delnthsorted(
            qh, facet[].vertices, hull_dim(qh), set_index_(facet[].neighbors, neighborp), 0)
        if qh[].DOintersections:
            printhyperplaneintersection(qh, fp, facet, neighbor, vertices, color)
        else:
            if qh[].DROPdim >= 0:
                fprintf(qh, 9119, fp.address, cformat("OFF 3 1 1 # ridge between f%d f%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            else:
                qh[].printoutvar = qh[].printoutvar + 1
                fprintf(qh, 9120, fp.address, cformat("# ridge between f%d f%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            for vertex in vertices:
                for k in range(Int(hull_dim(qh))):
                    if k != Int(qh[].DROPdim):
                        fprintf(qh, 9121, fp.address, cformat("%8.4g "), Float64(vertex[].point[k]))
                fprintf(qh, 9122, fp.address, cformat("\n"))
            if qh[].DROPdim >= 0:
                fprintf(qh, 9123, fp.address, cformat("3 0 1 2 %8.4g %8.4g %8.4g\n"), Float64(color[0]), Float64(color[1]), Float64(color[2]))
        set_free(qh, vertices)


def printfacetNvertex_nonsimplicial(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], id: Int32, format: Int32) raises QhullFailure:
    """qh_printfacetNvertex_nonsimplicial: print the vertices of each ridge of facet, with id."""
    if facet[].has(Facet.VISIBLE) and qh[].NEWfacets:
        return
    for ridge in facet[].ridges:
        if format == PRINTtriangles:
            fprintf(qh, 9124, fp.address, cformat("%d "), Int32(hull_dim(qh)))
        fprintf(qh, 9125, fp.address, cformat("%d "), Int32(id))
        var rvertices = ridge[].vertices
        if (ridge[].top == facet) != ORIENTclock:
            for vertex in rvertices:
                fprintf(qh, 9126, fp.address, cformat("%d "), Int32(pointid(qh, vertex[].point)))
        else:
            for i in range(Int(set_size(qh, rvertices))):
                fprintf(qh, 9127, fp.address, cformat("%d "), Int32(pointid(qh, reverse12_at(rvertices, i)[].point)))
        fprintf(qh, 9128, fp.address, cformat("\n"))


def printfacetNvertex_simplicial(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], format: Int32) raises QhullFailure:
    """qh_printfacetNvertex_simplicial: print the vertices of a simplicial facet, oriented."""
    var fvertices = facet[].vertices
    if format == PRINToff or format == PRINTtriangles:
        fprintf(qh, 9129, fp.address, cformat("%d "), Int32(set_size(qh, fvertices)))
    if (facet[].has(Facet.TOPORIENT) != ORIENTclock) or (
            hull_dim(qh) > 2 and not facet[].has(Facet.SIMPLICIAL)):
        for vertex in fvertices:
            fprintf(qh, 9130, fp.address, cformat("%d "), Int32(pointid(qh, vertex[].point)))
    else:
        for i in range(Int(set_size(qh, fvertices))):
            fprintf(qh, 9131, fp.address, cformat("%d "), Int32(pointid(qh, reverse12_at(fvertices, i)[].point)))
    fprintf(qh, 9132, fp.address, cformat("\n"))


def printfacetheader_set(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet], set: Set[Float64], coplanar: Bool) raises QhullFailure:
    """The outside set or coplanar set part of qh_printfacetheader (codes 9168/9169, 9171/9172)."""
    var furthest = set_last(set)
    var size = set_size(qh, set)
    if size < 6:
        if coplanar:
            fprintf(qh, 9171, fp.address, cformat("    - coplanar set(furthest p%d):\n"), Int32(pointid(qh, furthest)))
        else:
            fprintf(qh, 9168, fp.address, cformat("    - outside set(furthest p%d):\n"), Int32(pointid(qh, furthest)))
        for point in set:
            printpoint(qh, fp, cstr("     "), point)
    elif size < 21:
        if coplanar:
            printpoints(qh, fp, cstr("    - coplanar set:"), set)
        else:
            printpoints(qh, fp, cstr("    - outside set:"), set)
    else:
        if coplanar:
            fprintf(qh, 9172, fp.address, cformat("    - coplanar set:  %d points."), Int32(size))
        else:
            fprintf(qh, 9169, fp.address, cformat("    - outside set:  %d points."), Int32(size))
        printpoint(qh, fp, cstr("  Furthest"), furthest)


def printfacetheader(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet]) raises QhullFailure:
    """qh_printfacetheader: prints header fields of a facet to fp."""
    if facet == MERGE_RIDGE:
        fprintf(qh, 9133, fp.address, cformat(" MERGEridge\n"))
        return
    elif facet == DUPLICATE_RIDGE:
        fprintf(qh, 9134, fp.address, cformat(" DUPLICATEridge\n"))
        return
    elif not facet:
        fprintf(qh, 9135, fp.address, cformat(" NULLfacet\n"))
        return
    qh[].old_randomdist = qh[].RANDOMdist
    qh[].RANDOMdist = False
    fprintf(qh, 9136, fp.address, cformat("- f%d\n"), Int32(facet_id(facet)))
    fprintf(qh, 9137, fp.address, cformat("    - flags:"))
    if facet[].has(Facet.TOPORIENT):
        fprintf(qh, 9138, fp.address, cformat(" top"))
    else:
        fprintf(qh, 9139, fp.address, cformat(" bottom"))
    if facet[].has(Facet.SIMPLICIAL):
        fprintf(qh, 9140, fp.address, cformat(" simplicial"))
    if facet[].has(Facet.TRICOPLANAR):
        fprintf(qh, 9141, fp.address, cformat(" tricoplanar"))
    if facet[].has(Facet.UPPERDELAUNAY):
        fprintf(qh, 9142, fp.address, cformat(" upperDelaunay"))
    if facet[].has(Facet.VISIBLE):
        fprintf(qh, 9143, fp.address, cformat(" visible"))
    if facet[].has(Facet.NEWFACET):
        fprintf(qh, 9144, fp.address, cformat(" newfacet"))
    if facet[].has(Facet.TESTED):
        fprintf(qh, 9145, fp.address, cformat(" tested"))
    if not facet[].has(Facet.GOOD):
        fprintf(qh, 9146, fp.address, cformat(" notG"))
    if facet[].has(Facet.SEEN) and qh[].IStracing:
        fprintf(qh, 9147, fp.address, cformat(" seen"))
    if facet[].has(Facet.SEEN2) and qh[].IStracing:
        fprintf(qh, 9418, fp.address, cformat(" seen2"))
    if facet[].has(Facet.ISAREA):
        fprintf(qh, 9419, fp.address, cformat(" isarea"))
    if facet[].has(Facet.COPLANARHORIZON):
        fprintf(qh, 9148, fp.address, cformat(" coplanarhorizon"))
    if facet[].has(Facet.MERGEHORIZON):
        fprintf(qh, 9149, fp.address, cformat(" mergehorizon"))
    if facet[].has(Facet.CYCLEDONE):
        fprintf(qh, 9420, fp.address, cformat(" cycledone"))
    if facet[].has(Facet.KEEPCENTRUM):
        fprintf(qh, 9150, fp.address, cformat(" keepcentrum"))
    if facet[].has(Facet.DUPRIDGE):
        fprintf(qh, 9151, fp.address, cformat(" dupridge"))
    if facet[].has(Facet.MERGERIDGE) and not facet[].has(Facet.MERGERIDGE2):
        fprintf(qh, 9152, fp.address, cformat(" mergeridge1"))
    if facet[].has(Facet.MERGERIDGE2):
        fprintf(qh, 9153, fp.address, cformat(" mergeridge2"))
    if facet[].has(Facet.NEWMERGE):
        fprintf(qh, 9154, fp.address, cformat(" newmerge"))
    if facet[].has(Facet.FLIPPED):
        fprintf(qh, 9155, fp.address, cformat(" flipped"))
    if facet[].has(Facet.NOTFURTHEST):
        fprintf(qh, 9156, fp.address, cformat(" notfurthest"))
    if facet[].has(Facet.DEGENERATE):
        fprintf(qh, 9157, fp.address, cformat(" degenerate"))
    if facet[].has(Facet.REDUNDANT):
        fprintf(qh, 9158, fp.address, cformat(" redundant"))
    fprintf(qh, 9159, fp.address, cformat("\n"))
    if facet[].has(Facet.ISAREA):
        fprintf(qh, 9160, fp.address, cformat("    - area: %2.2g\n"), Float64(facet[].area()))
    elif qh[].NEWfacets and facet[].has(Facet.VISIBLE) and facet[].f:
        fprintf(qh, 9161, fp.address, cformat("    - replacement: f%d\n"), Int32(facet_id(facet[].f)))
    elif facet[].has(Facet.NEWFACET):
        if facet[].f and facet[].f != facet:
            fprintf(qh, 9162, fp.address, cformat("    - shares same visible/horizon as f%d\n"), Int32(facet_id(facet[].f)))
    elif facet[].has(Facet.TRICOPLANAR):  # !isarea
        if facet[].f:
            fprintf(qh, 9163, fp.address, cformat("    - owner of normal & centrum is facet f%d\n"), Int32(facet_id(facet[].f)))
    elif facet[].f:
        fprintf(qh, 9164, fp.address, cformat("    - was horizon to f%d\n"), Int32(facet_id(facet[].f)))
    if nummerge(facet) == MAXnummerge:
        fprintf(qh, 9427, fp.address, cformat("    - merges: %dmax\n"), Int32(MAXnummerge))
    elif nummerge(facet):
        fprintf(qh, 9165, fp.address, cformat("    - merges: %d\n"), Int32(nummerge(facet)))
    printpointid(qh, fp, cstr("    - normal: "), hull_dim(qh), facet[].normal, IDunknown)
    fprintf(qh, 9166, fp.address, cformat("    - offset: %10.7g\n"), Float64(facet[].offset))
    if qh[].CENTERtype == AS_VORONOI or facet[].center:
        printcenter(qh, fp, PRINTfacets, cstr("    - center: "), facet)
    if facet[].maxoutside > qh[].DISTround:  # initial value, qh_MAXoutside
        fprintf(qh, 9167, fp.address, cformat("    - maxoutside: %10.7g\n"), Float64(facet[].maxoutside))
    var outsideset = facet[].outsideset
    if outsideset and outsideset[0]:  # !SETempty_
        printfacetheader_set(qh, fp, facet, outsideset, False)
        fprintf(qh, 9170, fp.address, cformat("    - furthest distance= %2.2g\n"), Float64(facet[].furthestdist))
    var coplanarset = facet[].coplanarset
    if coplanarset and coplanarset[0]:
        printfacetheader_set(qh, fp, facet, coplanarset, True)
        var dist: Float64
        zinc_(qh, Zdistio)
        dist = distplane_value(qh, set_last(coplanarset), facet)
        fprintf(qh, 9173, fp.address, cformat("      furthest distance= %2.2g\n"), Float64(dist))
    printvertices(qh, fp, cstr("    - vertices:"), facet[].vertices)
    fprintf(qh, 9174, fp.address, cformat("    - neighboring facets:"))
    for neighbor in facet[].neighbors:
        if neighbor == MERGE_RIDGE:
            fprintf(qh, 9175, fp.address, cformat(" MERGEridge"))
        elif neighbor == DUPLICATE_RIDGE:
            fprintf(qh, 9176, fp.address, cformat(" DUPLICATEridge"))
        else:
            fprintf(qh, 9177, fp.address, cformat(" f%d"), Int32(facet_id(neighbor)))
    fprintf(qh, 9178, fp.address, cformat("\n"))
    qh[].RANDOMdist = qh[].old_randomdist


def printfacetridges(qh: Ref[QhT], fp: Ref[NoneType], facet: Ref[Facet]) raises QhullFailure:
    """qh_printfacetridges: prints ridges of a facet to fp."""
    var numridges: Int32 = 0
    var ridges = facet[].ridges
    if facet[].has(Facet.VISIBLE) and qh[].NEWfacets:
        fprintf(qh, 9179, fp.address, cformat("    - ridges (tentative ids):"))
        for ridge in ridges:
            fprintf(qh, 9180, fp.address, cformat(" r%d"), Int32(ridge_id(ridge)))
        fprintf(qh, 9181, fp.address, cformat("\n"))
    else:
        fprintf(qh, 9182, fp.address, cformat("    - ridges:\n"))
        for ridge in ridges:
            ridge[].put(Ridge.SEEN, False)
        if hull_dim(qh) == 3:
            var ridge = ridges[0]
            while ridge and not ridge[].has(Ridge.SEEN):
                ridge[].put(Ridge.SEEN, True)
                printridge(qh, fp, ridge)
                numridges += 1
                ridge = nextridge3d(ridge, facet, None)
        else:
            for neighbor in facet[].neighbors:
                for ridge in ridges:
                    if otherfacet_(ridge, facet) == neighbor and not ridge[].has(Ridge.SEEN):
                        ridge[].put(Ridge.SEEN, True)
                        printridge(qh, fp, ridge)
                        numridges += 1
        var n = set_size(qh, ridges)
        if n == 1 and facet[].has(Facet.NEWFACET) and qh[].NEWtentative:
            fprintf(qh, 9411, fp.address, cformat("     - horizon ridge to visible facet\n"))
        if numridges != n:
            fprintf(qh, 9183, fp.address, cformat("     - all ridges:"))
            for ridge in ridges:
                fprintf(qh, 9184, fp.address, cformat(" r%d"), Int32(ridge_id(ridge)))
            fprintf(qh, 9185, fp.address, cformat("\n"))
        # non-3d ridges w/o non-simplicial neighbors
        for ridge in ridges:
            if not ridge[].has(Ridge.SEEN):
                printridge(qh, fp, ridge)


def printfacets(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printfacets: prints facetlist and/or facet set in output format."""
    qh[].old_randomdist = qh[].RANDOMdist
    qh[].RANDOMdist = False
    if qh[].CDDoutput and (format == PRINTcentrums or format == PRINTpointintersect or format == PRINToff):
        fprintf(qh, 7056, ferr(qh).address, cformat("qhull warning: CDD format is not available for centrums, halfspace\nintersections, and OFF file format.\n"))
    if format == PRINTnone:
        pass  # print nothing
    elif format == PRINTaverage:
        var vertices = facetvertices(qh, facetlist, facets, printall)
        var center = getcenter(qh, vertices)
        fprintf(qh, 9186, fp.address, cformat("%d 1\n"), Int32(hull_dim(qh)))
        printpointid(qh, fp, None, hull_dim(qh), center, IDunknown)
        mem_free(qh, center, qh[].normal_size)
        set_tempfree(qh, vertices)
    elif format == PRINTextremes:
        if qh[].DELAUNAY:
            printextremes_d(qh, fp, facetlist, facets, printall)
        elif hull_dim(qh) == 2:
            printextremes_2d(qh, fp, facetlist, facets, printall)
        else:
            printextremes(qh, fp, facetlist, facets, printall)
    elif format == PRINToptions:
        fprintf(qh, 9187, fp.address, cformat("Options selected for Qhull %s:\n%s\n"), cformat(VERSION), Ref(to=qh[].qhull_options).address)
    elif format == PRINTpoints and not qh[].VORONOI:
        printpoints_out(qh, fp, facetlist, facets, printall)
    elif format == PRINTqhull:
        var cmds = commands(qh)
        fprintf(qh, 9188, fp.address, cformat("%s | %s\n"), cptr(cmds[0]), cptr(cmds[1]))
    elif format == PRINTsize:
        fprintf(qh, 9189, fp.address, cformat("0\n2 "))
        real_1(qh, fp, 9190, qh[].totarea)
        real_1(qh, fp, 9191, qh[].totvol)
        fprintf(qh, 9192, fp.address, cformat("\n"))
    elif format == PRINTsummary:
        var numfacets = Int32(0)
        var numsimplicial = Int32(0)
        var totneighbors = Int32(0)
        var numridges = Int32(0)
        var numcoplanars = Int32(0)
        var numtricoplanars = Int32(0)
        countfacets(qh, facetlist, facets, printall, numfacets, numsimplicial,
                    totneighbors, numridges, numcoplanars, numtricoplanars)
        var vertices = facetvertices(qh, facetlist, facets, printall)
        fprintf(qh, 9193, fp.address, cformat("10 %d %d %d %d %d %d %d %d %d %d\n2 "), Int32(hull_dim(qh)), Int32(qh[].num_points + set_size(qh, qh[].other_points)), Int32(qh[].num_vertices), Int32(qh[].num_facets - qh[].num_visible), Int32(set_size(qh, vertices)), Int32(numfacets), Int32(numcoplanars), Int32(numfacets - numsimplicial), Int32(zval_(qh, Zdelvertextot)), Int32(numtricoplanars))
        set_tempfree(qh, vertices)
        var outerplane = Float64(0)
        var innerplane = Float64(0)
        outerinner(qh, None, maybe(outerplane), maybe(innerplane))
        fprintf(qh, 9194, fp.address, cformat("%6.16g %6.16g\n"), Float64(outerplane), Float64(innerplane))
    elif format == PRINTvneighbors:
        printvneighbors(qh, fp, facetlist, facets, printall)
    elif qh[].VORONOI and format == PRINToff:
        printvoronoi(qh, fp, format, facetlist, facets, printall)
    elif qh[].VORONOI and format == PRINTgeom:
        printbegin(qh, fp, format, facetlist, facets, printall)
        printvoronoi(qh, fp, format, facetlist, facets, printall)
        printend(qh, fp, format, facetlist, facets, printall)
    elif qh[].VORONOI and (format == PRINTvertices or format == PRINTinner or format == PRINTouter):
        printvdiagram(qh, fp, format, facetlist, facets, printall)
    else:
        printbegin(qh, fp, format, facetlist, facets, printall)
        var facet = facetlist
        while facet and facet[].next:
            printafacet(qh, fp, format, facet, printall)
            facet = facet[].next
        for facet in facets:
            printafacet(qh, fp, format, facet, printall)
        printend(qh, fp, format, facetlist, facets, printall)
    qh[].RANDOMdist = qh[].old_randomdist


def printhyperplaneintersection(qh: Ref[QhT], fp: Ref[NoneType], facet1: Ref[Facet], facet2: Ref[Facet], vertices: Set[Vertex],
                                color: Ref[Float64]) raises QhullFailure:
    """qh_printhyperplaneintersection: print Geomview OFF or 4OFF for the intersection of two hyperplanes."""
    var buf = Array[Float64, 4](fill=0.0)
    printhyperplaneintersection_impl(qh, fp, facet1, facet2, vertices, color, buf)


@inline(.never)
def printhyperplaneintersection_impl(qh: Ref[QhT], fp: Ref[NoneType], facet1: Ref[Facet], facet2: Ref[Facet],
                                     vertices: Set[Vertex], color: Ref[Float64], mut buf: Array[Float64, 4]) raises QhullFailure:
    var dist1: Float64
    var dist2: Float64
    var nearzero1 = CBool(False)
    var nearzero2 = CBool(False)
    var p = Ref(to=buf[0])
    var costheta = getangle(qh, facet1[].normal, facet2[].normal)
    var denominator = 1 - costheta * costheta
    var i = set_size(qh, vertices)
    if hull_dim(qh) == 3:
        fprintf(qh, 9195, fp.address, cformat("VECT 1 %d 1 %d 1 "), Int32(i), Int32(i))
    elif hull_dim(qh) == 4 and qh[].DROPdim >= 0:
        fprintf(qh, 9196, fp.address, cformat("OFF 3 1 1 "))
    else:
        qh[].printoutvar = qh[].printoutvar + 1
    fprintf(qh, 9197, fp.address, cformat("# intersect f%d f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var mindenom = 1 / (10.0 * qh[].MAXabs_coord)
    for vertex in vertices:
        zadd_(qh, Zdistio, 2)
        dist1 = distplane_value(qh, vertex[].point, facet1)
        dist2 = distplane_value(qh, vertex[].point, facet2)
        var s = divzero(-dist1 + costheta * dist2, denominator, mindenom, nearzero1)
        var t = divzero(-dist2 + costheta * dist1, denominator, mindenom, nearzero2)
        if nearzero1 or nearzero2:
            s = 0.0
            t = 0.0
        var k = Int(hull_dim(qh))
        while k > 0:
            k -= 1
            p[k] = vertex[].point[k] + facet1[].normal[k] * s
                      + facet2[].normal[k] * t
        if qh[].PRINTdim <= 3:
            projectdim3(qh, p, p)
            fprintf(qh, 9198, fp.address, cformat("%8.4g %8.4g %8.4g # "), Float64(p[0]), Float64(p[1]), Float64(p[2]))
        else:
            fprintf(qh, 9199, fp.address, cformat("%8.4g %8.4g %8.4g %8.4g # "), Float64(p[0]), Float64(p[1]), Float64(p[2]), Float64(p[3]))
        if nearzero1 or nearzero2:
            fprintf(qh, 9200, fp.address, cformat("p%d(coplanar facets)\n"), Int32(pointid(qh, vertex[].point)))
        else:
            fprintf(qh, 9201, fp.address, cformat("projected p%d\n"), Int32(pointid(qh, vertex[].point)))
    if hull_dim(qh) == 3:
        fprintf(qh, 9202, fp.address, cformat("%8.4g %8.4g %8.4g 1.0\n"), Float64(color[0]), Float64(color[1]), Float64(color[2]))
    elif hull_dim(qh) == 4 and qh[].DROPdim >= 0:
        fprintf(qh, 9203, fp.address, cformat("3 0 1 2 %8.4g %8.4g %8.4g 1.0\n"), Float64(color[0]), Float64(color[1]), Float64(color[2]))


def printline3geom(qh: Ref[QhT], fp: Ref[NoneType], pointA: Ref[Float64], pointB: Ref[Float64], color: Ref[Float64]) raises QhullFailure:
    """qh_printline3geom: prints a line as a VECT, projected to 3-d."""
    var buf = Array[Float64, 8](fill=0.0)  # pA[4], pB[4]
    printline3geom_impl(qh, fp, pointA, pointB, color, buf)


@inline(.never)
def printline3geom_impl(qh: Ref[QhT], fp: Ref[NoneType], pointA: Ref[Float64], pointB: Ref[Float64], color: Ref[Float64], mut buf: Array[Float64, 8]) raises QhullFailure:
    var pA = Ref(to=buf[0])
    var pB = pA + 4
    projectdim3(qh, pointA, pA)
    projectdim3(qh, pointB, pB)
    if (fabs_(pA[0] - pB[0]) > 1e-3) or (fabs_(pA[1] - pB[1]) > 1e-3) or (
            fabs_(pA[2] - pB[2]) > 1e-3):
        fprintf(qh, 9204, fp.address, cformat("VECT 1 2 1 2 1\n"))
        for k in range(3):
            fprintf(qh, 9205, fp.address, cformat("%8.4g "), Float64(pB[k]))
        fprintf(qh, 9206, fp.address, cformat(" # p%d\n"), Int32(pointid(qh, pointB)))
    else:
        fprintf(qh, 9207, fp.address, cformat("VECT 1 1 1 1 1\n"))
    for k in range(3):
        fprintf(qh, 9208, fp.address, cformat("%8.4g "), Float64(pA[k]))
    fprintf(qh, 9209, fp.address, cformat(" # p%d\n"), Int32(pointid(qh, pointA)))
    fprintf(qh, 9210, fp.address, cformat("%8.4g %8.4g %8.4g 1\n"), Float64(color[0]), Float64(color[1]), Float64(color[2]))


def printneighborhood(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetA: Ref[Facet], facetB_in: Ref[Facet], printall: Bool) raises QhullFailure:
    """qh_printneighborhood: print neighborhood of one or two facets."""
    var facetB = facetB_in
    if format == PRINTnone:
        return
    findgood_all(qh, qh[].facet_list)
    if facetA == facetB:
        facetB = None
    var facets = set_temp[Facet](qh, 2 * (set_size(qh, facetA[].neighbors) + 1))
    qh[].visit_id = qh[].visit_id + 1
    var facet = facetA
    while facet:
        if visitid(facet) != qh[].visit_id:
            facet[].visitid = qh[].visit_id
            set_append(qh, facets, facet)
        for neighbor in facet[].neighbors:
            if visitid(neighbor) == qh[].visit_id:
                continue
            neighbor[].visitid = qh[].visit_id
            if printall or not skipfacet(qh, neighbor):
                set_append(qh, facets, neighbor)
        facet = facetB if facet == facetA else None
    printfacets(qh, fp, format, None, facets, printall)
    set_tempfree(qh, facets)


def printpoint(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], point: Ref[Float64]) raises QhullFailure:
    """qh_printpoint: prints the coordinates of a point."""
    var id = Int32(pointid(qh, point))
    printpointid(qh, fp, string, hull_dim(qh), point, id)


def printpointid(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], dim: Int32, point: Ref[Float64], id: Int32) raises QhullFailure:
    """qh_printpointid: prints the coordinates of a point, with its id if string."""
    if not point:
        return
    if string:
        fprintf(qh, 9211, fp.address, cformat("%s"), string.address)
        if id != IDunknown and id != -3:  # qh_IDnone
            fprintf(qh, 9212, fp.address, cformat(" p%d: "), Int32(id))
    var p = point
    for _ in range(Int(dim)):
        var r = p[]
        p += 1
        if string:
            fprintf(qh, 9213, fp.address, cformat(" %8.4g"), Float64(r))
        else:
            real_1(qh, fp, 9214, r)
    fprintf(qh, 9215, fp.address, cformat("\n"))


def printpoint3(qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64]) raises QhullFailure:
    """qh_printpoint3: prints 2-d, 3-d, or 4-d point as Geomview 3-d coordinates."""
    var buf = Array[Float64, 4](fill=0.0)
    printpoint3_impl(qh, fp, point, buf)


@inline(.never)
def printpoint3_impl(qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64], mut buf: Array[Float64, 4]) raises QhullFailure:
    var p = Ref(to=buf[0])
    projectdim3(qh, point, p)
    for k in range(3):
        fprintf(qh, 9216, fp.address, cformat("%8.4g "), Float64(p[k]))
    fprintf(qh, 9217, fp.address, cformat(" # p%d\n"), Int32(pointid(qh, point)))


def printpoints_out_coplanar(qh: Ref[QhT], facet: Ref[Facet], points: Set[Float64], printall: Bool):
    """The coplanar points of a facet for qh_printpoints_out."""
    if not printall and skipfacet(qh, facet):
        return
    var coplanarset = facet[].coplanarset
    if not coplanarset:
        return
    for point in coplanarset:
        var id = Int32(pointid(qh, point))
        if id >= 0:
            points[Int(id)] = point


def printpoints_out(qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printpoints_out: prints vertices, coplanar/inside points, for facets by their point coordinates."""
    var allpoints = qh[].num_points + set_size(qh, qh[].other_points)
    var numpoints: Int32 = 0
    var points = set_temp[Float64](qh, allpoints)
    set_zero(qh, points, 0, allpoints)
    var vertices = facetvertices(qh, facetlist, facets, printall)
    for vertex in vertices:
        var id = Int32(pointid(qh, vertex[].point))
        if id >= 0:
            points[Int(id)] = vertex[].point
    if qh[].KEEPinside or qh[].KEEPcoplanar or qh[].KEEPnearinside:
        var facet = facetlist
        while facet and facet[].next:
            printpoints_out_coplanar(qh, facet, points, printall)
            facet = facet[].next
        for facet in facets:
            printpoints_out_coplanar(qh, facet, points, printall)
    set_tempfree(qh, vertices)
    var point_n = set_size(qh, points)
    for point_i in range(Int(point_n)):
        if points[Int(Int32(point_i))]:
            numpoints += 1
    if qh[].CDDoutput:
        var cmds = commands(qh)
        fprintf(qh, 9218, fp.address, cformat("%s | %s\nbegin\n%d %d real\n"), cptr(cmds[0]), cptr(cmds[1]), Int32(numpoints), Int32(hull_dim(qh) + 1))
    else:
        fprintf(qh, 9219, fp.address, cformat("%d\n%d\n"), Int32(hull_dim(qh)), Int32(numpoints))
    for point_i in range(Int(point_n)):
        var point = points[Int(Int32(point_i))]
        if point:
            if qh[].CDDoutput:
                fprintf(qh, 9220, fp.address, cformat("1 "))
            printpoint(qh, fp, None, point)
    if qh[].CDDoutput:
        fprintf(qh, 9221, fp.address, cformat("end\n"))
    set_tempfree(qh, points)


def printpointvect(qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64], normal: Ref[Float64], center: Ref[Float64], radius: Float64,
                   color: Ref[Float64]) raises QhullFailure:
    """qh_printpointvect: prints a 2-d, 3-d, or 4-d point as 3-d VECT's relative to normal or to center point."""
    var buf = Array[Float64, 8](fill=0.0)  # diff[4], pointA[4]
    printpointvect_impl(qh, fp, point, normal, center, radius, color, buf)


@inline(.never)
def printpointvect_impl(qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64], normal: Ref[Float64], center: Ref[Float64],
                        radius: Float64, color: Ref[Float64], mut buf: Array[Float64, 8]) raises QhullFailure:
    var diff = Ref(to=buf[0])
    var pointA = diff + 4
    var k = Int(hull_dim(qh))
    while k > 0:
        k -= 1
        if center:
            diff[k] = point[k] - center[k]
        elif normal:
            diff[k] = normal[k]
        else:
            diff[k] = 0.0
    if center:
        normalize2(qh, diff, hull_dim(qh), True, None, None)
    k = Int(hull_dim(qh))
    while k > 0:
        k -= 1
        pointA[k] = point[k] + diff[k] * radius
    printline3geom(qh, fp, point, pointA, color)


def printpointvect2(qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64], normal: Ref[Float64], center: Ref[Float64], radius: Float64) raises QhullFailure:
    """qh_printpointvect2: prints a 2-d, 3-d, or 4-d point as 2 3-d VECT's for an imprecise point."""
    var buf = Array[Float64, 6](fill=1.0)  # red[3], yellow[3]
    buf[1] = 0.0
    buf[2] = 0.0
    buf[5] = 0.0
    printpointvect2_impl(qh, fp, point, normal, center, radius, buf)


@inline(.never)
def printpointvect2_impl(qh: Ref[QhT], fp: Ref[NoneType], point: Ref[Float64], normal: Ref[Float64], center: Ref[Float64],
                         radius: Float64, mut buf: Array[Float64, 6]) raises QhullFailure:
    var red = Ref(to=buf[0])
    printpointvect(qh, fp, point, normal, center, radius, red)
    printpointvect(qh, fp, point, normal, center, -radius, red + 3)


def printridge(qh: Ref[QhT], fp: Ref[NoneType], ridge: Ref[Ridge]) raises QhullFailure:
    """qh_printridge: prints the information in a ridge."""
    fprintf(qh, 9222, fp.address, cformat("     - r%d"), Int32(ridge_id(ridge)))
    if ridge[].has(Ridge.TESTED):
        fprintf(qh, 9223, fp.address, cformat(" tested"))
    if ridge[].has(Ridge.NONCONVEX):
        fprintf(qh, 9224, fp.address, cformat(" nonconvex"))
    if ridge[].has(Ridge.MERGEVERTEX):
        fprintf(qh, 9421, fp.address, cformat(" mergevertex"))
    if ridge[].has(Ridge.MERGEVERTEX2):
        fprintf(qh, 9422, fp.address, cformat(" mergevertex2"))
    if ridge[].has(Ridge.SIMPLICIALTOP):
        fprintf(qh, 9425, fp.address, cformat(" simplicialtop"))
    if ridge[].has(Ridge.SIMPLICIALBOT):
        fprintf(qh, 9423, fp.address, cformat(" simplicialbot"))
    fprintf(qh, 9225, fp.address, cformat("\n"))
    printvertices(qh, fp, cstr("           vertices:"), ridge[].vertices)
    if ridge[].top and ridge[].bottom:
        fprintf(qh, 9226, fp.address, cformat("           between f%d and f%d\n"), Int32(facet_id(ridge[].top)), Int32(facet_id(ridge[].bottom)))


def printspheres(qh: Ref[QhT], fp: Ref[NoneType], vertices: Set[Vertex], radius: Float64) raises QhullFailure:
    """qh_printspheres: prints 3-d vertices as OFF spheres."""
    qh[].printoutnum = qh[].printoutnum + 1
    fprintf(qh, 9227, fp.address, cformat("""{appearance {-edge -normal normscale 0} {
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
    for vertex in vertices:
        fprintf(qh, 9228, fp.address, cformat("%8.4g 0 0 0 # v%d\n 0 %8.4g 0 0\n0 0 %8.4g 0\n"), Float64(radius), Int32(vertex_id(vertex)), Float64(radius), Float64(radius))
        printpoint3(qh, fp, vertex[].point)
        fprintf(qh, 9229, fp.address, cformat("1\n"))
    fprintf(qh, 9230, fp.address, cformat("}}}\n"))


def printvdiagram(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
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
        fprintf(qh, 6219, ferr(qh).address, cformat("qhull internal error (qh_printvdiagram): unknown print format %d.\n"), Int32(format))
        errexit(qh, qh_ERRqhull)
    var isLower = CBool(False)
    var numcenters = Int32(0)
    var vertices = markvoronoi(qh, facetlist, facets, printall, isLower,
                                                       numcenters)
    var totcount = printvdiagram2(qh, None, VoronoiCallback(0, 0), vertices.of[Vertex](), innerouter, False)
    fprintf(qh, 9231, fp.address, cformat("%d\n"), Int32(totcount))
    _ = printvdiagram2(qh, fp, printvridge, vertices.of[Vertex](), innerouter, True)  # inorder
    set_tempfree(qh, vertices)


def printvdiagram2(qh: Ref[QhT], fp: Ref[NoneType], printvridge: VoronoiCallback, vertices: Set[Vertex], innerouter: Int32,
                   inorder: Bool) raises QhullFailure -> Int32:
    """qh_printvdiagram2: visit all pairs of input sites (vertices) for selected Voronoi vertices."""
    var totcount: Int32 = 0
    var vertex = qh[].vertex_list
    while vertex and vertex[].next:
        vertex[].put(Vertex.SEEN, False)
        vertex = vertex[].next
    var vertex_n = set_size(qh, vertices)
    for vertex_i in range(Int(vertex_n)):
        vertex = vertices[Int(Int32(vertex_i))]
        if vertex:
            if qh[].GOODvertex > 0 and Int32(pointid(qh, vertex[].point)) + 1 != qh[].GOODvertex:
                continue
            totcount += eachvoronoi(qh, fp, printvridge, vertex, False, innerouter, inorder)  # !qh_ALL
    return totcount


def printvertex(qh: Ref[QhT], fp: Ref[NoneType], vertex: Ref[Vertex]) raises QhullFailure:
    """qh_printvertex: prints the information in a vertex."""
    var count = 0
    if not vertex:
        fprintf(qh, 9234, fp.address, cformat("  NULLvertex\n"))
        return
    fprintf(qh, 9235, fp.address, cformat("- p%d(v%d):"), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)))
    var point = vertex[].point
    if point:
        for _ in range(Int(hull_dim(qh))):
            var r = point[]
            point += 1
            fprintf(qh, 9236, fp.address, cformat(" %5.2g"), Float64(r))
    if vertex[].has(Vertex.DELETED):
        fprintf(qh, 9237, fp.address, cformat(" deleted"))
    if vertex[].has(Vertex.DELRIDGE):
        fprintf(qh, 9238, fp.address, cformat(" delridge"))
    if vertex[].has(Vertex.NEWFACET):
        fprintf(qh, 9415, fp.address, cformat(" newfacet"))
    if vertex[].has(Vertex.SEEN) and qh[].IStracing:
        fprintf(qh, 9416, fp.address, cformat(" seen"))
    if vertex[].has(Vertex.SEEN2) and qh[].IStracing:
        fprintf(qh, 9417, fp.address, cformat(" seen2"))
    fprintf(qh, 9239, fp.address, cformat("\n"))
    if vertex[].neighbors:
        fprintf(qh, 9240, fp.address, cformat("  neighbors:"))
        for neighbor in vertex[].neighbors:
            count += 1
            if count % 100 == 0:
                fprintf(qh, 9241, fp.address, cformat("\n     "))
            fprintf(qh, 9242, fp.address, cformat(" f%d"), Int32(facet_id(neighbor)))
        fprintf(qh, 9243, fp.address, cformat("\n"))


def printvertexlist(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printvertexlist: print vertices used by a list or set of facets."""
    var vertices = facetvertices(qh, facetlist, facets, printall)
    fprintf(qh, 9244, fp.address, cformat("%s"), string.address)
    for vertex in vertices:
        printvertex(qh, fp, vertex)
    set_tempfree(qh, vertices)


def printvertices(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], vertices: Set[Vertex]) raises QhullFailure:
    """qh_printvertices: prints vertices in a set."""
    fprintf(qh, 9245, fp.address, cformat("%s"), string.address)
    for vertex in vertices:
        fprintf(qh, 9246, fp.address, cformat(" p%d(v%d)"), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)))
    fprintf(qh, 9247, fp.address, cformat("\n"))


def vneighbor_id(facet: Ref[Facet]) -> Int64:
    """neighbor->visitid ? neighbor->visitid - 1 : 0 - neighbor->id (unsigned arithmetic, printed with %d)."""
    if visitid(facet):
        return Int64(Int32(bitcast_i32(visitid(facet) - 1)))
    return Int64(Int32(bitcast_i32(UInt32(0) - facet[].id)))


@inline(.always)
def bitcast_i32(value: UInt32) -> Int32:
    return Int32(Int64(value) - (Int64(1) << 32) if value >= UInt32(1) << 31 else Int64(value))


def printvneighbors_coplanar(qh: Ref[QhT], facet: Ref[Facet], coplanar_points: Set[Facet]) raises QhullFailure:
    var coplanarset = facet[].coplanarset
    if not coplanarset:
        return
    for point in coplanarset:
        point_add(qh, coplanar_points, point, facet)


def printvneighbors(qh: Ref[QhT], fp: Ref[NoneType], facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printvneighbors: print vertex neighbors of vertices in facetlist and facets ('FN')."""
    var numpoints = qh[].num_points + set_size(qh, qh[].other_points)
    var numfacets = Int32(0)
    var numsimplicial = Int32(0)
    var totneighbors = Int32(0)
    var numridges = Int32(0)
    var numcoplanars = Int32(0)
    var numtricoplanars = Int32(0)
    countfacets(qh, facetlist, facets, printall, numfacets, numsimplicial, totneighbors,
                numridges, numcoplanars, numtricoplanars)  # sets facet->visitid
    fprintf(qh, 9248, fp.address, cformat("%d\n"), Int32(numpoints))
    vertexneighbors(qh)
    var vertices = facetvertices(qh, facetlist, facets, printall)
    var vertex_points = set_temp[Vertex](qh, numpoints)
    var coplanar_points = set_temp[Facet](qh, numpoints)
    set_zero(qh, vertex_points, 0, numpoints)
    set_zero(qh, coplanar_points, 0, numpoints)
    for vertex in vertices:
        point_add(qh, vertex_points, vertex[].point, vertex)
    var facet = facetlist
    while facet and facet[].next:
        printvneighbors_coplanar(qh, facet, coplanar_points)
        facet = facet[].next
    for facet in facets:
        printvneighbors_coplanar(qh, facet, coplanar_points)
    var vertex_n = set_size(qh, vertex_points)
    for vertex_i in range(Int(vertex_n)):
        var vertex = vertex_points[Int(Int32(vertex_i))]
        if vertex:
            var numneighbors = set_size(qh, vertex[].neighbors)
            fprintf(qh, 9249, fp.address, cformat("%d"), Int32(numneighbors))
            order_vertexneighbors(qh, vertex)
            for neighbor in vertex[].neighbors:
                fprintf(qh, 9250, fp.address, cformat(" %d"), Int32(vneighbor_id(neighbor)))
            fprintf(qh, 9251, fp.address, cformat("\n"))
        else:
            var cfacet = coplanar_points[Int(Int32(vertex_i))]
            if cfacet:
                fprintf(qh, 9252, fp.address, cformat("1 %d\n"), Int32(vneighbor_id(cfacet)))
            else:
                fprintf(qh, 9253, fp.address, cformat("0\n"))
    set_tempfree(qh, coplanar_points)
    set_tempfree(qh, vertex_points)
    set_tempfree(qh, vertices)


def printvoronoi_center(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facet: Ref[Facet], numfacets: UInt32, mut vid: Int32) raises QhullFailure:
    """The Voronoi center of one facet in qh_printvoronoi (codes 9260/9261 are equal)."""
    if visitid(facet) and visitid(facet) < numfacets:
        if format == PRINTgeom:
            fprintf(qh, 9260, fp.address, cformat("# %d f%d\n"), Int32(vid), Int32(facet_id(facet)))
            vid += 1
        printcenter(qh, fp, format, None, facet)


def printvoronoi(qh: Ref[QhT], fp: Ref[NoneType], format: Int32, facetlist: Ref[Facet], facets: Set[Facet], printall: Bool) raises QhullFailure:
    """qh_printvoronoi: print Voronoi diagram in 'o' or 'G' format."""
    var numvertices: Int32 = 0
    var vid: Int32 = 1
    var numfacets = UInt32(qh[].num_facets)
    var isLower = CBool(False)
    var numcenters = Int32(0)
    var vertices = markvoronoi(qh, facetlist, facets, printall, isLower,
                                                       numcenters)
    var vertex_n = set_size(qh, vertices)
    for vertex_i in range(Int(vertex_n)):
        var vertex = vertices[Int(Int32(vertex_i))]
        if vertex:
            numvertices += 1
            var numneighbors = 0
            var numinf = 0
            for neighbor in vertex[].neighbors:
                if visitid(neighbor) == 0:
                    numinf = 1
                elif visitid(neighbor) < numfacets:
                    numneighbors += 1
            if numinf and not numneighbors:
                vertices[Int(Int32(vertex_i))] = None
                numvertices -= 1
    if format == PRINTgeom:
        fprintf(qh, 9254, fp.address, cformat("{appearance {+edge -face} OFF %d %d 1 # Voronoi centers and cells\n"), Int32(numcenters), Int32(numvertices))
    else:
        fprintf(qh, 9255, fp.address, cformat("%d\n%d %d 1\n"), Int32(hull_dim(qh) - 1), Int32(numcenters), Int32(set_size(qh, vertices)))
    if format == PRINTgeom:
        for _ in range(Int(hull_dim(qh) - 1)):
            real_1(qh, fp, 9256, 0.0)
        fprintf(qh, 9257, fp.address, cformat(" 0 # infinity not used\n"))
    else:
        for _ in range(Int(hull_dim(qh) - 1)):
            real_1(qh, fp, 9258, qh_INFINITE)
        fprintf(qh, 9259, fp.address, cformat("\n"))
    var facet = facetlist
    while facet and facet[].next:
        printvoronoi_center(qh, fp, format, facet, numfacets, vid)
        facet = facet[].next
    if facets:
        for f in facets:
            if visitid(f) and visitid(f) < numfacets:
                if format == PRINTgeom:
                    fprintf(qh, 9261, fp.address, cformat("# %d f%d\n"), Int32(vid), Int32(facet_id(f)))
                    vid += 1
                printcenter(qh, fp, format, None, f)
    for vertex_i in range(Int(vertex_n)):
        var vertex = vertices[Int(Int32(vertex_i))]
        var numneighbors: Int32 = 0
        var numinf = 0
        if vertex:
            order_vertexneighbors(qh, vertex)
            for neighbor in vertex[].neighbors:
                if visitid(neighbor) == 0:
                    numinf = 1
                elif visitid(neighbor) < numfacets:
                    numneighbors += 1
        if format == PRINTgeom:
            if vertex:
                fprintf(qh, 9262, fp.address, cformat("%d"), Int32(numneighbors))
                for neighbor in vertex[].neighbors:
                    if visitid(neighbor) and visitid(neighbor) < numfacets:
                        fprintf(qh, 9263, fp.address, cformat(" %d"), Int32(visitid(neighbor)))
                fprintf(qh, 9264, fp.address, cformat(" # p%d(v%d)\n"), Int32(vertex_i), Int32(vertex_id(vertex)))
            else:
                fprintf(qh, 9265, fp.address, cformat(" # p%d is coplanar or isolated\n"), Int32(vertex_i))
        else:
            if numinf:
                numneighbors += 1
            fprintf(qh, 9266, fp.address, cformat("%d"), Int32(numneighbors))
            if vertex:
                for neighbor in vertex[].neighbors:
                    if visitid(neighbor) == 0:
                        if numinf:
                            numinf = 0
                            fprintf(qh, 9267, fp.address, cformat(" %d"), Int32(visitid(neighbor)))
                    elif visitid(neighbor) < numfacets:
                        fprintf(qh, 9268, fp.address, cformat(" %d"), Int32(visitid(neighbor)))
            fprintf(qh, 9269, fp.address, cformat("\n"))
    if format == PRINTgeom:
        fprintf(qh, 9270, fp.address, cformat("}\n"))
    set_tempfree(qh, vertices)


def printvnorm(qh: Ref[QhT], fp: Ref[NoneType], vertex: Ref[Vertex], vertexA: Ref[Vertex], centers: Set[Facet], unbounded: Bool) raises QhullFailure:
    """qh_printvnorm: print one separating plane of the Voronoi diagram for a pair of input sites."""
    var offset = Float64(0)
    var normal = detvnorm(qh, vertex, vertexA, centers, offset)
    fprintf(qh, 9271, fp.address, cformat("%d %d %d "), Int32(2 + hull_dim(qh)), Int32(pointid(qh, vertex[].point)), Int32(pointid(qh, vertexA[].point)))
    for k in range(Int(hull_dim(qh) - 1)):
        real_1(qh, fp, 9272, normal[k])
    real_1(qh, fp, 9273, offset)
    fprintf(qh, 9274, fp.address, cformat("\n"))


def printvridge(qh: Ref[QhT], fp: Ref[NoneType], vertex: Ref[Vertex], vertexA: Ref[Vertex], centers: Set[Facet], unbounded: Bool) raises QhullFailure:
    """qh_printvridge: print one ridge of the Voronoi diagram for a pair of input sites."""
    fprintf(qh, 9275, fp.address, cformat("%d %d %d"), Int32(set_size(qh, centers) + 2), Int32(pointid(qh, vertex[].point)), Int32(pointid(qh, vertexA[].point)))
    for facet in centers:
        fprintf(qh, 9276, fp.address, cformat(" %d"), Int32(visitid(facet)))
    fprintf(qh, 9277, fp.address, cformat("\n"))


def projectdim3(qh: Ref[QhT], source: Ref[Float64], destination: Ref[Float64]):
    """qh_projectdim3: project 2-d 3-d or 4-d point to a 3-d point."""
    var i = 0
    for k in range(Int(hull_dim(qh))):
        if hull_dim(qh) == 4:
            if k != Int(qh[].DROPdim):
                destination[i] = source[k]
                i += 1
        elif k == Int(qh[].DROPdim):
            destination[i] = 0.0
            i += 1
        else:
            destination[i] = source[k]
            i += 1
    while i < 3:
        destination[i] = 0.0
        i += 1


@inline(.always)
def fgets(buf: Ref[UInt8], size: Int32, stream: Ref[NoneType]) -> Ref[UInt8]:
    return external_call["fgets", Ref[UInt8]](buf, size, stream)


def readfeasible(qh: Ref[QhT], dim: Int32, curline: Ref[UInt8]) raises QhullFailure -> Int32:
    """qh_readfeasible: read feasible point from current line and qh.fin."""
    var firstline = Array[UInt8, MAXfirst + 1](fill=0)
    return readfeasible_impl(qh, dim, curline, firstline)


@inline(.never)
def readfeasible_impl(qh: Ref[QhT], dim: Int32, curline: Ref[UInt8], mut firstline: Array[UInt8, MAXfirst + 1]) raises QhullFailure -> Int32:
    var isfirst = True
    var linecount: Int32 = 0
    var tokcount: Int32 = 0
    var firstline_p = Ref(to=firstline[0])
    if not qh[].HALFspace:
        fprintf(qh, 6070, ferr(qh).address, cformat("qhull input error: feasible point(dim 1 coords) is only valid for halfspace intersection\n"))
        errexit(qh, qh_ERRinput)
    if qh[].feasible_string:
        fprintf(qh, 7057, ferr(qh).address, cformat("qhull input warning: feasible point(dim 1 coords) overrides 'Hn,n,n' feasible point for halfspace intersection\n"))
    qh[].feasible_point = qh_malloc[Float64](UInt64(dim) * 8)
    if not qh[].feasible_point:
        fprintf(qh, 6071, ferr(qh).address, cformat("qhull error: insufficient memory for feasible point\n"))
        errexit(qh, qh_ERRmem)
    var coords = qh[].feasible_point
    while True:
        var s: Ref[UInt8]
        if isfirst:
            s = curline
        else:
            s = fgets(firstline_p, Int32(MAXfirst), qh[].fin)
        if not s:
            break
        if isfirst:
            isfirst = False
        else:
            linecount += 1
        while s[]:
            while isspace(s[]):
                s += 1
            var t = Ref[UInt8]()
            var value = strtod_t(s, t)
            if s == t:
                break
            s = t
            coords[] = value
            coords += 1
            tokcount += 1
            if tokcount == dim:
                while isspace(s[]):
                    s += 1
                _ = strtod_t(s, t)
                if s != t:
                    fprintf(qh, 6072, ferr(qh).address, cformat("qhull input error: coordinates for feasible point do not finish out the line: %s\n"), s.address)
                    errexit(qh, qh_ERRinput)
                return linecount
    fprintf(qh, 6073, ferr(qh).address, cformat("qhull input error: only %d coordinates.  Could not read %d-d feasible point.\n"), Int32(tokcount), Int32(dim))
    errexit(qh, qh_ERRinput)
    return 0


comptime RBOX_COMMAND_SIZE = 256  # sizeof(qh->rbox_command)


@inline(.always)
def memcmp5(s: Ref[UInt8], word: Ref[UInt8], n: Int) -> Bool:
    """!memcmp(s, word, n)."""
    return external_call["memcmp", Int32](s, word, UInt64(n)) == 0


@inline(.always)
def rbox_command_add(qh: Ref[QhT], s: Ref[UInt8]):
    """strncat(qh->rbox_command, s, sizeof(qh->rbox_command)-1)."""
    _ = external_call["strncat", UInt64](Ref(to=qh[].rbox_command[0]), s, UInt64(RBOX_COMMAND_SIZE - 1))


def readpoints(qh: Ref[QhT], mut numpoints: Int32, mut dimension: Int32, mut ismalloc: CBool) raises QhullFailure -> Ref[Float64]:
    """qh_readpoints: read points from qh.fin into qh.first_point, qh.num_points."""
    var firstline = Array[UInt8, MAXfirst + 1](fill=0)
    return readpoints_impl(qh, numpoints, dimension, ismalloc, firstline)


@inline(.never)
def readpoints_impl(qh: Ref[QhT], mut numpoints: Int32, mut dimension: Int32, mut ismalloc: CBool,
                    mut firstline: Array[UInt8, MAXfirst + 1]) raises QhullFailure -> Ref[Float64]:
    var infinity = Ref[Float64]()
    var paraboloid: Float64
    var maxboloid: Float64 = -REALmax
    var coordp: Ref[Float64] = None
    var offsetp: Ref[Float64] = None
    var normalp: Ref[Float64] = None
    var s: Ref[UInt8] = None
    var t = Ref[UInt8]()
    var firstline_p = Ref(to=firstline[0])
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
    var isdelaunay = Bool(qh[].DELAUNAY) and not qh[].PROJECTinput
    var fin = qh[].fin
    if qh[].CDDinput:
        while True:
            s = fgets(firstline_p, Int32(MAXfirst), fin)
            if not s:
                break
            linecount += 1
            if qh[].HALFspace and linecount == 1 and isdigit(s[]):
                dimfeasible = strtol_s(s)
                while isspace(s[]):
                    s += 1
                if strtol_s(s) == 1:
                    linecount += readfeasible(qh, dimfeasible, s)
                else:
                    dimfeasible = 0
            elif memcmp5(firstline_p, cstr("begin"), 5) or memcmp5(firstline_p, cstr("BEGIN"), 5):
                break
            elif not qh[].rbox_command[0]:
                rbox_command_add(qh, s)
        if not s:
            fprintf(qh, 6074, ferr(qh).address, cformat("qhull input error: missing \"begin\" for cdd-formated input\n"))
            errexit(qh, qh_ERRinput)
    while not numinput:
        s = fgets(firstline_p, Int32(MAXfirst), fin)
        if not s:
            break
        linecount += 1
        if memcmp5(s, cstr("begin"), 5) or memcmp5(s, cstr("BEGIN"), 5):
            wasbegin = True
        while s[]:
            while isspace(s[]):
                s += 1
            if not s[]:
                break
            if not isdigit(s[]):
                if not qh[].rbox_command[0]:
                    rbox_command_add(qh, s)
                    firsttext = linecount
                break
            if not diminput:
                diminput = strtol_s(s)
            else:
                numinput = strtol_s(s)
                if numinput == 1 and diminput >= 2 and qh[].HALFspace and not qh[].CDDinput:
                    linecount += readfeasible(qh, diminput, s)  # checks if ok
                    dimfeasible = diminput
                    diminput = 0
                    numinput = 0
                else:
                    break
    if not s:
        fprintf(qh, 6075, ferr(qh).address, cformat("qhull input error: short input file.  Did not find dimension and number of points\n"))
        errexit(qh, qh_ERRinput)
    if diminput > numinput:
        var tempi = diminput  # exchange dim and n, e.g., for cdd input format
        diminput = numinput
        numinput = tempi
    if diminput < 2:
        fprintf(qh, 6220, ferr(qh).address, cformat("qhull input error: dimension %d (first or smaller number) should be at least 2\n"), Int32(diminput))
        errexit(qh, qh_ERRinput)
    if numinput < 1 or numinput > qh_POINTSmax:
        fprintf(qh, 6411, ferr(qh).address, cformat("qhull input error: expecting between 1 and %d points.  Got %d %d-d points\n"), Int32(qh_POINTSmax), Int32(numinput), Int32(diminput))
        errexit(qh, qh_ERRinput)
        # same error message in qh_initqhull_globals
    if isdelaunay and qh[].HALFspace:
        fprintf(qh, 6037, ferr(qh).address, cformat("qhull option error (qh_readpoints): can not use Delaunay('d') or Voronoi('v') with halfspace intersection('H')\n"))
        errexit(qh, qh_ERRinput)
        # otherwise corrupted memory allocations, same error message as in qh_initqhull_globals
    elif isdelaunay:
        qh[].PROJECTdelaunay = False
        if qh[].CDDinput:
            dimension = diminput
        else:
            dimension = diminput + 1
        numpoints = numinput
        if qh[].ATinfinity:
            numpoints = numpoints + 1
    elif qh[].HALFspace:
        dimension = diminput - 1
        numpoints = numinput
        if diminput < 3:
            fprintf(qh, 6221, ferr(qh).address, cformat("qhull input error: dimension %d (first number, includes offset) should be at least 3 for halfspaces\n"), Int32(diminput))
            errexit(qh, qh_ERRinput)
        if dimfeasible:
            if dimfeasible != dimension:
                fprintf(qh, 6222, ferr(qh).address, cformat("qhull input error: dimension %d of feasible point is not one less than dimension %d for halfspaces\n"), Int32(dimfeasible), Int32(diminput))
                errexit(qh, qh_ERRinput)
        else:
            setfeasible(qh, dimension)
    else:
        if qh[].CDDinput:
            dimension = diminput - 1
        else:
            dimension = diminput
        numpoints = numinput
    qh[].normal_size = dimension * 8  # for tracing with qh_printpoint
    if qh[].HALFspace:
        coordp = qh_malloc[Float64](UInt64(qh[].normal_size) + 8)
        qh[].half_space = coordp
        if qh[].CDDinput:
            offsetp = coordp
            normalp = offsetp + 1
        else:
            normalp = coordp
            offsetp = normalp + Int(UInt64(dimension))
    qh[].maxline = diminput * (REALdigits + 5)
    if qh[].maxline < 500:
        qh[].maxline = 500
    qh[].line = qh_malloc[UInt8](UInt64(qh[].maxline + 1))
    ismalloc = True  # use malloc since memory not setup
    var points = qh_malloc[Float64](UInt64(Int(numpoints) * Int(dimension)) * 8)  # numinput, diminput >= 2 by QH6220
    var coords = points
    qh[].temp_malloc = points
    if not coords or not qh[].line or (qh[].HALFspace and not qh[].half_space):
        fprintf(qh, 6076, ferr(qh).address, cformat("qhull error: insufficient memory to read %d points\n"), Int32(numinput))
        errexit(qh, qh_ERRmem)
    if isdelaunay and qh[].ATinfinity:
        infinity = points + Int(numinput) * Int(dimension)
        var k = Int(dimension) - 1
        while k:
            k -= 1
            infinity[k] = 0.0
    var maxcount = numinput * diminput
    paraboloid = 0.0
    var line = qh[].line
    while True:
        if not isfirst:
            s = fgets(line, qh[].maxline, fin)
        if not s:
            break
        if not isfirst:
            linecount += 1
            if s[] == UInt8(ord("e")) or s[] == UInt8(ord("E")):
                if memcmp5(s, cstr("end"), 3) or memcmp5(s, cstr("END"), 3):
                    if qh[].CDDinput:
                        break
                    elif wasbegin:
                        fprintf(qh, 7058, ferr(qh).address, cformat("qhull input warning: the input appears to be in cdd format.  If so, use 'Fd'\n"))
        var islong = False
        while s[]:
            while isspace(s[]):
                s += 1
            var value = strtod_t(s, t)
            if s == t:
                if not qh[].rbox_command[0]:
                    rbox_command_add(qh, s)
                if s[] and not firsttext:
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
            if qh[].HALFspace:
                if qh[].CDDinput:
                    coordp[] = -value  # both coefficients and offset
                else:
                    coordp[] = value
                coordp += 1
            else:
                coords[] = value
                coords += 1
                if qh[].CDDinput and not coordcount:
                    if value != 1.0:
                        fprintf(qh, 6077, ferr(qh).address, cformat("qhull input error: for cdd format, point at line %d does not start with '1'\n"), Int32(linecount))
                        errexit(qh, qh_ERRinput)
                    coords -= 1
                elif isdelaunay:
                    paraboloid += value * value
                    if qh[].ATinfinity:
                        if qh[].CDDinput:
                            infinity[Int(coordcount) - 1] = infinity[Int(coordcount) - 1] + value
                        else:
                            infinity[Int(coordcount)] = infinity[Int(coordcount)] + value
            coordcount += 1
            if coordcount == diminput:
                coordcount = 0
                if isdelaunay:
                    coords[] = paraboloid
                    coords += 1
                    if paraboloid > maxboloid:
                        maxboloid = paraboloid
                    paraboloid = 0.0
                elif qh[].HALFspace:
                    var nextp = coords
                    if not sethalfspace(qh, dimension, coords, nextp, normalp, offsetp,
                                        qh[].feasible_point):
                        fprintf(qh, 8048, ferr(qh).address, cformat("The halfspace was on line %d\n"), Int32(linecount))
                        if wasbegin:
                            fprintf(qh, 8049, ferr(qh).address, cformat("The input appears to be in cdd format.  If so, you should use option 'Fd'\n"))
                        errexit(qh, qh_ERRinput)
                    coords = nextp
                    coordp = qh[].half_space
                while isspace(s[]):
                    s += 1
                if s[]:
                    islong = True
                    if not firstlong:
                        firstlong = linecount
        if not islong and not firstshort and coordcount:
            firstshort = linecount
        if not isfirst and Int64(s.address) - Int64(line.address) >= Int64(qh[].maxline):
            fprintf(qh, 6078, ferr(qh).address, cformat("qhull input error: line %d contained more than %d characters\n"), Int32(linecount), Int32(Int64(s.address) - Int64(line.address)))  # WARN64
            errexit(qh, qh_ERRinput)
        isfirst = False
    if qh[].rbox_command[0]:
        # remove \n, previous qh_errexit's display command as two lines
        qh[].rbox_command[Int(strlen(Ref(to=qh[].rbox_command[0]))) - 1] = 0
    if tokcount != maxcount:
        var newnum = Int32(fmin_(Float64(numinput), Float64(tokcount // diminput)))
        if qh[].ALLOWshort:
            fprintf(qh, 7073, ferr(qh).address, cformat("qhull warning: instead of %d points in %d-d, input contains %d points and %d extra coordinates.\n"), Int32(numinput), Int32(diminput), Int32(tokcount // diminput), Int32(tokcount % diminput))
        else:
            fprintf(qh, 6410, ferr(qh).address, cformat("qhull error: instead of %d points in %d-d, input contains %d points and %d extra coordinates.\n"), Int32(numinput), Int32(diminput), Int32(tokcount // diminput), Int32(tokcount % diminput))
        if firsttext:
            fprintf(qh, 8051, ferr(qh).address, cformat("    Line %d is the first comment.\n"), Int32(firsttext))
        fprintf(qh, 8033, ferr(qh).address, cformat("    Line %d is the first point.\n"), Int32(firstpoint))
        if firstshort:
            fprintf(qh, 8052, ferr(qh).address, cformat("    Line %d is the first short line.\n"), Int32(firstshort))
        if firstlong:
            fprintf(qh, 8053, ferr(qh).address, cformat("    Line %d is the first long line.\n"), Int32(firstlong))
        if qh[].ALLOWshort:
            fprintf(qh, 8054, ferr(qh).address, cformat("    Continuing with %d points.\n"), Int32(newnum))
        else:
            fprintf(qh, 8077, ferr(qh).address, cformat("    Override with option 'Qa' (allow-short)\n"))
            errexit(qh, qh_ERRinput)
        numinput = newnum
        if isdelaunay and qh[].ATinfinity:
            var k = Int(tokcount % diminput)
            while k:
                k -= 1
                coords -= 1
                infinity[k] = infinity[k] - coords[]
            numpoints = newnum + 1
        else:
            coords -= Int(UInt64(tokcount % diminput))
            numpoints = newnum
    if isdelaunay and qh[].ATinfinity:
        var k = Int(dimension) - 1
        while k:
            k -= 1
            infinity[k] = infinity[k] / Float64(numinput)
        if coords == infinity:
            coords += Int(UInt64(Int(dimension) - 1))
        else:
            for kk in range(Int(dimension) - 1):
                coords[] = infinity[kk]
                coords += 1
        coords[] = maxboloid * 1.1
        coords += 1
    if external_call["strcmp", Int32](Ref(to=qh[].rbox_command[0]), cstr("./rbox D4")) == 0:
        fprintf(qh, 8055, ferr(qh).address, cformat("""
This is the qhull test case.  If any errors or core dumps occur,
recompile qhull with 'make new'.  If errors still occur, there is
an incompatibility.  You should try a different compiler.  You can also
change the choices in user_r.h.  If you discover the source of the problem,
please send mail to qhull_bug@qhull.org.

Type 'qhull' for a short list of options.
"""))
    qh_free(qh[].line)
    qh[].line = None
    if qh[].half_space:
        qh_free(qh[].half_space)
        qh[].half_space = None
    qh[].temp_malloc = None
    if tracing(qh, 1):
        fprintf(qh, 1008, ferr(qh).address, cformat("qh_readpoints: read in %d %d-dimensional points\n"), Int32(numinput), Int32(diminput))
    return points


def setfeasible(qh: Ref[QhT], dim: Int32) raises QhullFailure:
    """qh_setfeasible: set feasible point from qh.feasible_string in "n,n,n" or "n n n" format."""
    var tokcount: Int32 = 0
    var s = qh[].feasible_string
    if not s:
        fprintf(qh, 6223, ferr(qh).address, cformat("qhull input error: halfspace intersection needs a feasible point.  Either prepend the input with 1 point or use 'Hn,n,n'.  See manual.\n"))
        errexit(qh, qh_ERRinput)
    qh[].feasible_point = qh_malloc[Float64](UInt64(dim) * 8)
    if not qh[].feasible_point:
        fprintf(qh, 6079, ferr(qh).address, cformat("qhull error: insufficient memory for 'Hn,n,n'\n"))
        errexit(qh, qh_ERRmem)
    var coords = qh[].feasible_point
    while s[]:
        var value = strtod_s(s)
        tokcount += 1
        if tokcount > dim:
            fprintf(qh, 7059, ferr(qh).address, cformat("qhull input warning: more coordinates for 'H%s' than dimension %d\n"), qh[].feasible_string.address, Int32(dim))
            break
        coords[] = value
        coords += 1
        if s[]:
            s += 1
    tokcount += 1
    while tokcount <= dim:
        coords[] = 0.0
        coords += 1
        tokcount += 1


def skipfacet(qh: Ref[QhT], facet: Ref[Facet]) -> Bool:
    """qh_skipfacet: True if facet is not printed (PRINTgood, PRINTneighbors, thresholds)."""
    if qh[].PRINTneighbors:
        if facet[].has(Facet.GOOD):
            return not qh[].PRINTgood
        for neighbor in facet[].neighbors:
            if neighbor[].has(Facet.GOOD):
                return False
        return True
    elif qh[].PRINTgood:
        return not facet[].has(Facet.GOOD)
    elif not facet[].normal:
        return True
    return not inthresholds(qh, facet[].normal, None)


def skipfilename(qh: Ref[QhT], filename: Ref[UInt8]) raises QhullFailure -> Ref[UInt8]:
    """qh_skipfilename: returns pointer to character after filename (quoted or unquoted)."""
    var s = filename
    while s[] and isspace(s[]):
        s += 1
    var c = s[]
    s += 1
    if c == 0:
        fprintf(qh, 6204, ferr(qh).address, cformat("qhull input error: filename expected, none found.\n"))
        errexit(qh, qh_ERRinput)
    if c == UInt8(ord("'")) or c == UInt8(ord('"')):
        while s[] != c or s[-1] == UInt8(ord("\\")):
            if not s[]:
                fprintf(qh, 6203, ferr(qh).address, cformat("qhull input error: missing quote after filename -- %s\n"), filename.address)
                errexit(qh, qh_ERRinput)
            s += 1
        s += 1
    else:
        while s[] and not isspace(s[]):
            s += 1
    return s
