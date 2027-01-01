# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Determinants, roundoff, transforms, facet area and Voronoi centers (geom2_r.c)."""
from cstdio import cformat
from qhull_errors import QhullFailure
from std.ffi import external_call
from std.math import sqrt
from division import guarded_div
from qhull import Maybe, cstr, errexit, fprintf, qh_free, qh_malloc
from qhull_layout import *
from qhull_libqhull import joggle_restart
from qhull_global import option
from qhull_geom import (
    REAL_1, det2_, det3_, distplane_value, fabs_, facet_id, ferr, fmax_, gausselim, getcentrum, next_visit_id,
    pointid,
)
from qhull_mem import mem_alloc, mem_free
from qhull_poly import appendfacet, removefacet, tracing, vertex_id, vgetid_
from qhull_poly2 import AS_CENTRUM
from qhull_random import RANDOM_MAX, rand, random_int
from qhull_set import set_append, set_in, set_size, set_temp, set_tempfree, set_unique
from qhull_stat import wadd_, wmax_, wmin_, zinc_, zval_
from refs import CBool, Ref, Set
from structs import Facet, QhT, Vertex

comptime REALmin: Float64 = 2.2250738585072014e-308  # DBL_MIN
comptime JOGGLEdefault: Float64 = 30000.0  # qh_JOGGLEdefault
comptime JOGGLEincrease: Float64 = 10.0  # qh_JOGGLEincrease
comptime JOGGLEretry: Int32 = 2  # qh_JOGGLEretry
comptime JOGGLEagain: Int32 = 1  # qh_JOGGLEagain
comptime JOGGLEmaxincrease: Float64 = 1e-2  # qh_JOGGLEmaxincrease
comptime RATIOmaxsimplex: Float64 = 1.0e-3  # qh_RATIOmaxsimplex
comptime RATIOnearinside: Float64 = 5  # qh_RATIOnearinside
comptime COPLANARratio: Float64 = 3  # qh_COPLANARratio
comptime WIDEcoplanar: Float64 = 6  # qh_WIDEcoplanar


# --- helpers ---

@inline(.always)
def hull_dim(qh: Ref[QhT]) -> Int32:
    return qh[].hull_dim


@inline(.always)
def next_point(qh: Ref[QhT], point: Ref[Float64]) -> Ref[Float64]:
    """point += qh->hull_dim (the step of FORALLpoint_)."""
    return point + Int(hull_dim(qh))


@inline(.always)
def points_end(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32) -> Ref[Float64]:
    """points + qh->hull_dim * numpoints (the bound of FORALLpoint_)."""
    return points + Int(hull_dim(qh) * numpoints)


# --- geom2_r.c ---

def copypoints(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dimension: Int32) raises QhullFailure -> Ref[Float64]:
    """qh_copypoints: a qh_malloc'd copy of the points."""
    var size = numpoints * dimension * 8
    var newpoints = qh_malloc[Float64](UInt64(Int(size)))
    if not newpoints:
        fprintf(qh, 6004, ferr(qh).address, cformat("qhull error: insufficient memory to copy %d points\n"), Int32(numpoints))
        errexit(qh, qh_ERRmem)
    _ = external_call["memcpy", UInt64](newpoints, points, UInt64(Int(size)))
    return newpoints


def crossproduct(dim: Int32, vec_a: Ref[Float64], vec_b: Ref[Float64], vec_c: Ref[Float64]):
    """qh_crossproduct: vec_c = vec_a x vec_b (3-d only)."""
    if dim == 3:
        vec_c[0] = det2_(vec_a[1], vec_a[2], vec_b[1], vec_b[2])
        vec_c[1] = -det2_(vec_a[0], vec_a[2], vec_b[0], vec_b[2])
        vec_c[2] = det2_(vec_a[0], vec_a[1], vec_b[0], vec_b[1])


def determinant(qh: Ref[QhT], rows: Ref[Ref[Float64]], dim: Int32, mut nearzero: CBool) raises QhullFailure -> Float64:
    """qh_determinant: the determinant of a square matrix (rows are overwritten for dim > 3)."""
    var det = 0.0
    nearzero = False
    if dim < 2:
        fprintf(qh, 6005, ferr(qh).address, cformat("qhull internal error (qh_determinate): only implemented for dimension >= 2\n"))
        errexit(qh, qh_ERRqhull)
    elif dim == 2:
        var r0 = rows[0]
        var r1 = rows[1]
        det = det2_(r0[0], r0[1], r1[0], r1[1])
        if fabs_(det) < 10 * qh[].NEARzero[1]:
            nearzero = True
    elif dim == 3:
        var r0 = rows[0]
        var r1 = rows[1]
        var r2 = rows[2]
        det = det3_(r0[0], r0[1], r0[2], r1[0], r1[1], r1[2],
                    r2[0], r2[1], r2[2])
        if fabs_(det) < 10 * qh[].NEARzero[2]:
            nearzero = True
    else:
        var sign = CBool(False)
        gausselim(qh, rows, dim, dim, sign, nearzero)  # if nearzero, diagonal still ok
        det = 1.0
        for i in range(Int(dim) - 1, -1, -1):
            det *= rows[i][i]
        if sign:
            det = -det
    return det


def detjoggle(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dimension: Int32) raises QhullFailure -> Float64:
    """qh_detjoggle: the default joggle for 'QJ', from the roundoff error of the input."""
    var dround: Float64
    var maxabs = -REALmax
    var sumabs = 0.0
    var maxwidth = 0.0
    if qh[].SETroundoff:
        dround = qh[].DISTround  # 'En'
    else:
        for k in range(Int(dimension)):
            var abscoord: Float64
            if qh[].SCALElast and k == Int(dimension) - 1:
                abscoord = maxwidth
            elif qh[].DELAUNAY and k == Int(dimension) - 1:  # will qh_setdelaunay()
                abscoord = 2 * maxabs * maxabs
            else:
                var maxcoord = -REALmax
                var mincoord = REALmax
                var point = points
                var pointtemp = points_end(qh, points, numpoints)
                while point < pointtemp:
                    if maxcoord < point[k]:
                        maxcoord = point[k]
                    if mincoord > point[k]:
                        mincoord = point[k]
                    point = next_point(qh, point)
                if maxwidth < maxcoord - mincoord:
                    maxwidth = maxcoord - mincoord
                abscoord = fmax_(maxcoord, -mincoord)
            sumabs += abscoord
            if maxabs < abscoord:
                maxabs = abscoord
        dround = distround(qh, hull_dim(qh), maxabs, sumabs)
    var joggle = dround * JOGGLEdefault
    if joggle < REALepsilon * JOGGLEdefault:
        joggle = REALepsilon * JOGGLEdefault
    if tracing(qh, 2):
        fprintf(qh, 2001, ferr(qh).address, cformat("qh_detjoggle: joggle=%2.2g maxwidth=%2.2g\n"), Float64(joggle), Float64(maxwidth))
    return joggle


def detmaxoutside(qh: Ref[QhT]) raises QhullFailure:
    """qh_detmaxoutside: qh.MAXoutside, the maximum distance of a point above a facet."""
    var maxoutside = fmax_(qh[].max_outside, qh[].ONEmerge + qh[].DISTround)
    if maxoutside < qh[].MINoutside:
        maxoutside = qh[].MINoutside
    qh[].MAXoutside = maxoutside
    if tracing(qh, 3):
        fprintf(qh, 3056, ferr(qh).address, cformat("qh_detmaxoutside: MAXoutside %2.2g from qh.max_outside %2.2g, ONEmerge %2.2g, MINoutside %2.2g, DISTround %2.2g\n"), Float64(qh[].MAXoutside), Float64(qh[].max_outside), Float64(qh[].ONEmerge), Float64(qh[].MINoutside), Float64(qh[].DISTround))


def detroundoff(qh: Ref[QhT]) raises QhullFailure:
    """qh_detroundoff: the roundoff errors and the merge, visibility and coplanarity thresholds."""
    option(qh, "_max-width", r=qh[].MAXwidth)
    var hd = Float64(hull_dim(qh))
    if not qh[].SETroundoff:
        qh[].DISTround = distround(qh, hull_dim(qh), qh[].MAXabs_coord, qh[].MAXsumcoord)
        option(qh, "Error-roundoff", r=qh[].DISTround)
    qh[].MINdenom = qh[].MINdenom_1 * qh[].MAXabs_coord
    qh[].MINdenom_1_2 = sqrt(qh[].MINdenom_1 * hd)  # if will be normalized
    qh[].MINdenom_2 = qh[].MINdenom_1_2 * qh[].MAXabs_coord  # for inner product
    qh[].ANGLEround = 1.01 * hd * REALepsilon
    if qh[].RANDOMdist:
        qh[].ANGLEround = qh[].ANGLEround + qh[].RANDOMfactor
        if tracing(qh, 4):
            fprintf(qh, 4096, ferr(qh).address, cformat("qh_detroundoff: increase qh.ANGLEround by option 'R%2.2g'\n"), Float64(qh[].RANDOMfactor))
    if qh[].premerge_cos < REALmax / 2:
        qh[].premerge_cos = qh[].premerge_cos - qh[].ANGLEround
        if qh[].RANDOMdist:
            option(qh, "Angle-premerge-with-random", r=qh[].premerge_cos)
    if qh[].postmerge_cos < REALmax / 2:
        qh[].postmerge_cos = qh[].postmerge_cos - qh[].ANGLEround
        if qh[].RANDOMdist:
            option(qh, "Angle-postmerge-with-random", r=qh[].postmerge_cos)
    qh[].premerge_centrum = qh[].premerge_centrum + 2 * qh[].DISTround  # centrum and distplane_value
    qh[].postmerge_centrum = qh[].postmerge_centrum + 2 * qh[].DISTround
    if qh[].RANDOMdist and (qh[].MERGEexact or qh[].PREmerge):
        option(qh, "Centrum-premerge-with-random", r=qh[].premerge_centrum)
    if qh[].RANDOMdist and qh[].POSTmerge:
        option(qh, "Centrum-postmerge-with-random", r=qh[].postmerge_centrum)
    # ONEmerge, the max vertex offset for merging simplicial facets
    var maxangle = 1.0
    if maxangle > qh[].premerge_cos:
        maxangle = qh[].premerge_cos
    if maxangle > qh[].postmerge_cos:
        maxangle = qh[].postmerge_cos
    # max diameter * sin theta + DISTround for vertex to its hyperplane
    qh[].ONEmerge = sqrt(hd) * qh[].MAXwidth * sqrt(1.0 - maxangle * maxangle)
            + qh[].DISTround
    var maxrho = hd * qh[].premerge_centrum + qh[].DISTround
    if qh[].ONEmerge < maxrho:
        qh[].ONEmerge = maxrho
    maxrho = hd * qh[].postmerge_centrum + qh[].DISTround
    if qh[].ONEmerge < maxrho:
        qh[].ONEmerge = maxrho
    if qh[].MERGING:
        option(qh, "_one-merge", r=qh[].ONEmerge)
    qh[].NEARinside = qh[].ONEmerge * RATIOnearinside  # only used if qh->KEEPnearinside
    if qh[].JOGGLEmax < REALmax / 2 and (qh[].KEEPcoplanar or qh[].KEEPinside):
        qh[].KEEPnearinside = True  # adjust qh.NEARinside for joggle
        var maxdist = sqrt(hd) * qh[].JOGGLEmax + qh[].DISTround
        maxdist = 2 * maxdist  # vertex and coplanar point can joggle in opposite directions
        if qh[].NEARinside < maxdist:  # must agree with qh_nearcoplanar()
            qh[].NEARinside = maxdist
    if qh[].KEEPnearinside:
        option(qh, "_near-inside", r=qh[].NEARinside)
    if qh[].JOGGLEmax < qh[].DISTround:
        fprintf(qh, 6006, ferr(qh).address, cformat("qhull option error: the joggle for 'QJn', %.2g, is below roundoff for distance computations, %.2g\n"), Float64(qh[].JOGGLEmax), Float64(qh[].DISTround))
        errexit(qh, qh_ERRinput)
    if qh[].MINvisible > REALmax / 2:
        if not qh[].MERGING:
            qh[].MINvisible = qh[].DISTround
        elif hull_dim(qh) <= 3:
            qh[].MINvisible = qh[].premerge_centrum
        else:
            qh[].MINvisible = COPLANARratio * qh[].premerge_centrum
        if qh[].APPROXhull and qh[].MINvisible > qh[].MINoutside:
            qh[].MINvisible = qh[].MINoutside
        option(qh, "Visible-distance", r=qh[].MINvisible)
    if qh[].MAXcoplanar > REALmax / 2:
        qh[].MAXcoplanar = qh[].MINvisible
        option(qh, "U-max-coplanar", r=qh[].MAXcoplanar)
    if not qh[].APPROXhull:  # user may specify qh->MINoutside
        qh[].MINoutside = 2 * qh[].MINvisible
        if qh[].premerge_cos < REALmax / 2:
            var minoutside = (1 - qh[].premerge_cos) * qh[].MAXabs_coord
            if qh[].MINoutside < minoutside:
                qh[].MINoutside = minoutside
        option(qh, "Width-outside", r=qh[].MINoutside)
    qh[].WIDEfacet = qh[].MINoutside
    if qh[].WIDEfacet < WIDEcoplanar * qh[].MAXcoplanar:
        qh[].WIDEfacet = WIDEcoplanar * qh[].MAXcoplanar
    if qh[].WIDEfacet < WIDEcoplanar * qh[].MINvisible:
        qh[].WIDEfacet = WIDEcoplanar * qh[].MINvisible
    option(qh, "_wide-facet", r=qh[].WIDEfacet)
    if qh[].MINvisible > qh[].MINoutside + 3 * REALepsilon and not qh[].BESToutside \
            and not qh[].FORCEoutput:
        fprintf(qh, 7001, ferr(qh).address, cformat("qhull input warning: minimum visibility V%.2g is greater than \nminimum outside W%.2g.  Flipped facets are likely.\n"), Float64(qh[].MINvisible), Float64(qh[].MINoutside))
    qh[].max_vertex = qh[].DISTround
    qh[].min_vertex = -qh[].DISTround
    # numeric constants reported in printsummary
    detmaxoutside(qh)


def detsimplex(qh: Ref[QhT], apex: Ref[Float64], points: Set[Float64], dim: Int32, mut nearzero: CBool) raises QhullFailure -> Float64:
    """qh_detsimplex: the determinant of the simplex of apex and the first dim points (in qh.gm_matrix)."""
    zinc_(qh, Zdetsimplex)
    var gmcoord = qh[].gm_matrix
    var rows = qh[].gm_row
    var i: Int32 = 0
    for point in points:
        if i == dim:
            break
        rows[Int(i)] = gmcoord
        i += 1
        for k in range(Int(dim)):
            gmcoord[] = point[k] - apex[k]
            gmcoord += 1
    if i < dim:
        fprintf(qh, 6007, ferr(qh).address, cformat("qhull internal error (qh_detsimplex): #points %d < dimension %d\n"), Int32(i), Int32(dim))
        errexit(qh, qh_ERRqhull)
    var det = determinant(qh, rows, dim, nearzero)
    if tracing(qh, 2):
        fprintf(qh, 2002, ferr(qh).address, cformat("qh_detsimplex: det=%2.2g for point p%d, dim %d, nearzero? %d\n"), Float64(det), Int32(pointid(qh, apex)), Int32(dim), Int32(nearzero.value))
    return det


def distnorm(dim: Int32, point: Ref[Float64], normal: Ref[Float64], mut offsetp: Float64) -> Float64:
    """qh_distnorm: the distance from point to the hyperplane normal, *offsetp."""
    var dist = offsetp
    for k in range(Int(dim)):
        dist += point[k] * normal[k]
    return dist


def distround(qh: Ref[QhT], dimension: Int32, maxabs: Float64, maxsumabs: Float64) raises QhullFailure -> Float64:
    """qh_distround: the maximum roundoff error for a distance computation."""
    var maxdistsum = sqrt(Float64(dimension)) * maxabs
    if maxdistsum > maxsumabs:
        maxdistsum = maxsumabs
    var maxround = REALepsilon * (Float64(dimension) * maxdistsum * 1.01 + maxabs)  # adds maxabs for offset
    if qh[].RANDOMdist:
        var delta = qh[].RANDOMfactor * maxabs
        maxround += delta
        if tracing(qh, 4):
            fprintf(qh, 4092, ferr(qh).address, cformat("qh_distround: increase roundoff by random delta %2.2g for option 'R%2.2g'\n"), Float64(delta), Float64(qh[].RANDOMfactor))
    if tracing(qh, 4):
        fprintf(qh, 4008, ferr(qh).address, cformat("qh_distround: %2.2g, maxabs %2.2g, maxsumabs %2.2g, maxdistsum %2.2g\n"), Float64(maxround), Float64(maxabs), Float64(maxsumabs), Float64(maxdistsum))
    return maxround


def divzero(numer: Float64, denom: Float64, mindenom1: Float64, mut zerodiv: CBool) -> Float64:
    """qh_divzero: numer/denom, or 0.0 with *zerodiv set if the quotient would be too large."""
    if numer < mindenom1 and numer > -mindenom1:
        var numerx = fabs_(numer)
        var denomx = fabs_(denom)
        if numerx < denomx:
            zerodiv = False
            return guarded_div(numer, denom)
        else:
            zerodiv = True
            return 0.0
    var temp = denom / numer
    if temp > mindenom1 or temp < -mindenom1:
        zerodiv = False
        return guarded_div(numer, denom)
    else:
        zerodiv = True
        return 0.0


def facetarea(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure -> Float64:
    """qh_facetarea: the area of a facet (projected area for Delaunay)."""
    var area = 0.0
    if facet[].has(Facet.SIMPLICIAL):
        var apex = facet[].vertices[0]
        area = facetarea_simplex(qh, hull_dim(qh), apex[].point, facet[].vertices, apex,
                                 facet[].has(Facet.TOPORIENT), facet[].normal,
                                 Ref(to=facet[].offset))
    else:
        var centrum: Ref[Float64]
        if qh[].CENTERtype == AS_CENTRUM:
            centrum = facet[].center
        else:
            centrum = getcentrum(qh, facet)
        for ridge in facet[].ridges:
            area += facetarea_simplex(qh, hull_dim(qh), centrum, ridge[].vertices, None,
                                      ridge[].top == facet, facet[].normal,
                                      Ref(to=facet[].offset))
        if qh[].CENTERtype != AS_CENTRUM:
            mem_free(qh, centrum, qh[].normal_size)
    if facet[].has(Facet.UPPERDELAUNAY) and qh[].DELAUNAY:
        area = -area  # the normal should be [0,...,1]
    if tracing(qh, 4):
        fprintf(qh, 4009, ferr(qh).address, cformat("qh_facetarea: f%d area %2.2g\n"), Int32(facet_id(facet)), Float64(area))
    return area


def facetarea_simplex(qh: Ref[QhT], dim: Int32, apex: Ref[Float64], vertices: Set[Vertex], notvertex: Ref[Vertex],
                      toporient: Bool, normal: Ref[Float64], offset: Ref[Float64]) raises QhullFailure -> Float64:
    """qh_facetarea_simplex: the area of the simplex of apex and a base of vertices, projected to
    the plane [normal, *offset] (in qh.gm_matrix)."""
    var gmcoord = qh[].gm_matrix
    var rows = qh[].gm_row
    var i: Int32 = 0
    for vertex in vertices:
        if vertex == notvertex:
            continue
        rows[Int(i)] = gmcoord
        i += 1
        var point = vertex[].point
        if notvertex:
            for k in range(Int(dim)):
                gmcoord[] = point[k] - apex[k]
                gmcoord += 1
        else:
            var dist = offset[]
            for k in range(Int(dim)):
                dist += point[k] * normal[k]
            if dist < -qh[].WIDEfacet:
                zinc_(qh, Znoarea)
                return 0.0
            for k in range(Int(dim)):
                gmcoord[] = (point[k] - dist * normal[k]) - apex[k]
                gmcoord += 1
    if i != dim - 1:
        fprintf(qh, 6008, ferr(qh).address, cformat("qhull internal error (qh_facetarea_simplex): #points %d != dim %d -1\n"), Int32(i), Int32(dim))
        errexit(qh, qh_ERRqhull)
    rows[Int(i)] = gmcoord
    if qh[].DELAUNAY:
        for j in range(Int(dim) - 1):
            rows[j][Int(dim) - 1] = 0.0
        for _ in range(Int(dim)):
            gmcoord[] = 0.0
            gmcoord += 1
        rows[Int(dim) - 1][Int(dim) - 1] = -1.0
    else:
        for k in range(Int(dim)):
            gmcoord[] = normal[k]
            gmcoord += 1
    zinc_(qh, Zdetfacetarea)
    var nearzero = CBool(False)
    var area = determinant(qh, rows, dim, nearzero)
    if toporient:
        area = -area
    area *= qh[].AREAfactor
    if tracing(qh, 4):
        fprintf(qh, 4010, ferr(qh).address, cformat("qh_facetarea_simplex: area=%2.2g for point p%d, toporient %d, nearzero? %d\n"), Float64(area), Int32(pointid(qh, apex)), Int32(toporient), Int32(nearzero.value))
    return area


def facetcenter(qh: Ref[QhT], vertices: Set[Vertex]) raises QhullFailure -> Ref[Float64]:
    """qh_facetcenter: a temporary point, the Voronoi center of a facet's vertices."""
    var points = set_temp[Float64](qh, set_size(qh, vertices))
    for vertex in vertices:
        set_append(qh, points, vertex[].point)
    var center = voronoi_center(qh, hull_dim(qh) - 1, points)
    set_tempfree(qh, points)
    return center


def findgooddist(qh: Ref[QhT], point: Ref[Float64], facetA: Ref[Facet], mut distp: Float64, mut facetlist: Ref[Facet]) raises QhullFailure -> Ref[Facet]:
    """qh_findgooddist: the good facet furthest above point, searching the visible facets from
    facetA (assumed visible); moves the visible facets it meets to the end of qh.facet_list."""
    var bestdist: Float64 = -REALmax
    var dist: Float64
    var bestfacet: Ref[Facet] = None
    var goodseen = False
    if facetA[].has(Facet.GOOD):
        zinc_(qh, Zcheckpart)  # calls from check_bestdist occur after print stats
        bestdist = distplane_value(qh, point, facetA)
        bestfacet = facetA
        goodseen = True
    removefacet(qh, facetA)
    appendfacet(qh, facetA)
    facetlist = facetA
    facetA[].visitid = next_visit_id(qh)
    var facet = facetlist
    while facet and facet[].next:
        var visit_id = qh[].visit_id
        for neighbor in facet[].neighbors:
            if neighbor[].visitid == visit_id:
                continue
            neighbor[].visitid = visit_id
            if goodseen and not neighbor[].has(Facet.GOOD):
                continue
            zinc_(qh, Zcheckpart)
            dist = distplane_value(qh, point, neighbor)
            if dist > 0:
                removefacet(qh, neighbor)
                appendfacet(qh, neighbor)
                if neighbor[].has(Facet.GOOD):
                    goodseen = True
                    if dist > bestdist:
                        bestdist = dist
                        bestfacet = neighbor
        facet = facet[].next
    if bestfacet:
        distp = bestdist
        if tracing(qh, 2):
            fprintf(qh, 2003, ferr(qh).address, cformat("qh_findgooddist: p%d is %2.2g above good facet f%d\n"), Int32(pointid(qh, point)), Float64(bestdist), Int32(facet_id(bestfacet)))
        return bestfacet
    if tracing(qh, 4):
        fprintf(qh, 4011, ferr(qh).address, cformat("qh_findgooddist: no good facet for p%d above f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facetA)))
    return None


def furthestnewvertex(qh: Ref[QhT], unvisited: UInt32, facet: Ref[Facet], mut maxdistp: Float64) raises QhullFailure -> Ref[Vertex]:
    """qh_furthestnewvertex: the furthest unvisited new vertex (qh.newvertex_list) above facet."""
    var maxvertex: Ref[Vertex] = None
    var dist: Float64
    var maxdist = 0.0
    var vertex = qh[].newvertex_list
    while vertex and vertex[].next:
        if vertex[].has(Vertex.NEWFACET) and vertex[].visitid <= unvisited:
            vertex[].visitid = qh[].vertex_visit
            dist = distplane_value(qh, vertex[].point, facet)
            if dist > maxdist:
                maxdist = dist
                maxvertex = vertex
        vertex = vertex[].next
    if tracing(qh, 4):
        fprintf(qh, 4085, ferr(qh).address, cformat("qh_furthestnewvertex: v%d dist %2.2g is furthest new vertex for f%d\n"), Int32(vgetid_(maxvertex)), Float64(maxdist), Int32(facet_id(facet)))
    maxdistp = maxdist
    return maxvertex


def furthestvertex(qh: Ref[QhT], facetA: Ref[Facet], facetB: Ref[Facet], mut maxdistp: Float64, mut mindistp: Float64) raises QhullFailure -> Ref[Vertex]:
    """qh_furthestvertex: the vertex of facetA (not in facetB) furthest above facetB, or NULL."""
    var maxvertex: Ref[Vertex] = None
    var dist: Float64
    var maxdist = -REALmax
    var mindist = REALmax
    qh[].vertex_visit = qh[].vertex_visit + 1
    var vertex_visit = qh[].vertex_visit
    for vertex in facetB[].vertices:
        vertex[].visitid = vertex_visit
    for vertex in facetA[].vertices:
        if vertex[].visitid != vertex_visit:
            vertex[].visitid = vertex_visit
            zinc_(qh, Zvertextests)
            dist = distplane_value(qh, vertex[].point, facetB)
            if not maxvertex:
                maxdist = dist
                mindist = dist
                maxvertex = vertex
            elif dist > maxdist:
                maxdist = dist
                maxvertex = vertex
            elif dist < mindist:
                mindist = dist
    if not maxvertex:
        if tracing(qh, 3):
            fprintf(qh, 3067, ferr(qh).address, cformat("qh_furthestvertex: all vertices of f%d are in f%d.  Returning 0.0 for max and mindist\n"), Int32(facet_id(facetA)), Int32(facet_id(facetB)))
        maxdist = 0.0
        mindist = 0.0
    elif tracing(qh, 4):
        fprintf(qh, 4084, ferr(qh).address, cformat("qh_furthestvertex: v%d dist %2.2g is furthest (mindist %2.2g) of f%d above f%d\n"), Int32(vertex_id(maxvertex)), Float64(maxdist), Float64(mindist), Int32(facet_id(facetA)), Int32(facet_id(facetB)))
    maxdistp = maxdist
    mindistp = mindist
    return maxvertex


def getarea(qh: Ref[QhT], facetlist: Ref[Facet]) raises QhullFailure:
    """qh_getarea: the area of each facet, and qh.totarea and qh.totvol."""
    if qh[].hasAreaVolume:
        return
    if qh[].REPORTfreq != 0:
        fprintf(qh, 8020, ferr(qh).address, cformat("computing area of each facet and volume of the convex hull\n"))
    elif tracing(qh, 1):
        fprintf(qh, 1001, ferr(qh).address, cformat("qh_getarea: computing area for each facet and its volume to qh.interior_point (dist*area/dim)\n"))
    qh[].totvol = 0.0
    qh[].totarea = 0.0
    var dist: Float64
    var facet = facetlist
    while facet and facet[].next:
        if not facet[].normal or (facet[].has(Facet.UPPERDELAUNAY) and qh[].ATinfinity):
            facet = facet[].next
            continue
        if not facet[].has(Facet.ISAREA):
            facet[].area() = facetarea(qh, facet)
            facet[].put(Facet.ISAREA, True)
        var area = facet[].area()
        if qh[].DELAUNAY:
            if facet[].has(Facet.UPPERDELAUNAY) == Bool(qh[].UPPERdelaunay):
                qh[].totarea = qh[].totarea + area
        else:
            qh[].totarea = qh[].totarea + area
            dist = distplane_value(qh, qh[].interior_point, facet)
            qh[].totvol = qh[].totvol + -dist * area / Float64(hull_dim(qh))
        if qh[].PRINTstatistics:
            wadd_(qh, Wareatot, area)
            wmax_(qh, Wareamax, area)
            wmin_(qh, Wareamin, area)
        facet = facet[].next
    qh[].hasAreaVolume = True


def gram_schmidt(qh: Ref[QhT], dim: Int32, rows: Ref[Ref[Float64]]) -> Bool:
    """qh_gram_schmidt: modified Gram-Schmidt orthogonalization of rows[dim][dim]; False if a norm is 0."""
    for i in range(Int(dim)):
        var rowi = rows[i]
        var norm = 0.0
        for k in range(Int(dim)):
            norm += rowi[k] * rowi[k]
        norm = sqrt(norm)
        wmin_(qh, Wmindenom, norm)
        if norm == 0.0:  # either 0 or overflow due to sqrt
            return False
        for k in range(Int(dim) - 1, -1, -1):
            rowi[k] = rowi[k] / norm
        for j in range(i + 1, Int(dim)):
            var rowj = rows[j]
            norm = 0.0
            for k in range(Int(dim)):
                norm += rowi[k] * rowj[k]
            for k in range(Int(dim) - 1, -1, -1):
                rowj[k] = rowj[k] - rowi[k] * norm
    return True


def inthresholds(qh: Ref[QhT], normal: Ref[Float64], anglep: Maybe[Float64]) -> Bool:
    """qh_inthresholds: True if normal is within qh.lower_/upper_threshold; *anglep (may be NULL)
    sums the threshold differences."""
    var within = True
    if anglep:
        anglep.value()[] = 0.0
    var lower = qh[].lower_threshold
    var upper = qh[].upper_threshold
    for k in range(Int(hull_dim(qh))):
        var threshold = lower[k]
        if threshold > -REALmax / 2:
            if normal[k] < threshold:
                within = False
            if anglep:
                threshold -= normal[k]
                anglep.value()[] = anglep.value()[] + fabs_(threshold)
        if upper[k] < REALmax / 2:
            threshold = upper[k]
            if normal[k] > threshold:
                within = False
            if anglep:
                threshold -= normal[k]
                anglep.value()[] = anglep.value()[] + fabs_(threshold)
    return within


def joggleinput(qh: Ref[QhT]) raises QhullFailure:
    """qh_joggleinput: joggle the input points by a random amount in [-qh.JOGGLEmax, qh.JOGGLEmax]."""
    if not qh[].input_points:  # first call
        qh[].input_points = qh[].first_point
        qh[].input_malloc = qh[].POINTSmalloc
        var size = qh[].num_points * hull_dim(qh) * 8
        qh[].first_point = qh_malloc[Float64](UInt64(Int(size)))
        if not qh[].first_point:
            fprintf(qh, 6009, ferr(qh).address, cformat("qhull error: insufficient memory to joggle %d points\n"), Int32(qh[].num_points))
            errexit(qh, qh_ERRmem)
        qh[].POINTSmalloc = True
        if qh[].JOGGLEmax == 0.0:
            qh[].JOGGLEmax = detjoggle(qh, qh[].input_points, qh[].num_points, hull_dim(qh))
            option(qh, "QJoggle", r=qh[].JOGGLEmax)
    else:  # repeated call
        if not qh[].RERUN and qh[].build_cnt > JOGGLEretry:
            if ((qh[].build_cnt - JOGGLEretry - 1) % JOGGLEagain) == 0:
                var maxjoggle = qh[].MAXwidth * JOGGLEmaxincrease
                if qh[].JOGGLEmax < maxjoggle:
                    qh[].JOGGLEmax = qh[].JOGGLEmax * JOGGLEincrease
                    if qh[].JOGGLEmax > maxjoggle:
                        qh[].JOGGLEmax = maxjoggle
        option(qh, "QJoggle", r=qh[].JOGGLEmax)
    if qh[].build_cnt > 1 and qh[].JOGGLEmax > fmax_(qh[].MAXwidth / 4, 0.1):
        fprintf(qh, 6010, ferr(qh).address, cformat("qhull input error (qh_joggleinput): the current joggle for 'QJn', %.2g, is too large for the width\nof the input.  If possible, recompile Qhull with higher-precision reals.\n"), Float64(qh[].JOGGLEmax))
        errexit(qh, qh_ERRinput)
    # for some reason, using qh->ROTATErandom and qh_RANDOMseed does not repeat the run. Use 'TRn' instead
    var seed = rand(qh)
    option(qh, "_joggle-seed", i=seed)
    if tracing(qh, 0):
        fprintf(qh, 6, ferr(qh).address, cformat("qh_joggleinput: joggle input by %4.4g with seed %d\n"), Float64(qh[].JOGGLEmax), Int32(seed))
    var inputp = qh[].input_points
    var coordp = qh[].first_point
    var randa = 2.0 * qh[].JOGGLEmax / RANDOM_MAX
    var randb = -qh[].JOGGLEmax
    var size = Int(qh[].num_points * hull_dim(qh))
    for i in range(size):
        var randr = random_int(qh)
        coordp[i] = inputp[i] + (randr * randa + randb)
    if qh[].DELAUNAY:
        qh[].last_newhigh = REALmax
        qh[].last_high = REALmax
        qh[].last_low = REALmax
        setdelaunay(qh, hull_dim(qh), qh[].num_points, qh[].first_point)


def maxabsval(normal: Ref[Float64], dim: Int32) -> Ref[Float64]:
    """qh_maxabsval: the address of the coordinate with the largest absolute value."""
    var maxval = -REALmax
    var maxp: Ref[Float64] = None
    for k in range(Int(dim)):
        var absval = fabs_(normal[k])
        if absval > maxval:
            maxval = absval
            maxp = normal + k
    return maxp


def maxmin(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dimension: Int32) raises QhullFailure -> Set[Float64]:
    """qh_maxmin: a temporary set of the min and max points for each dimension; sets qh.MAXabs_coord,
    qh.MAXsumcoord, qh.MAXwidth and qh.NEARzero."""
    qh[].max_outside = 0.0
    qh[].MAXabs_coord = 0.0
    qh[].MAXwidth = -REALmax
    qh[].MAXsumcoord = 0.0
    qh[].min_vertex = 0.0
    qh[].WAScoplanar = False
    if qh[].ZEROcentrum:
        qh[].ZEROall_ok = True
    # the consistency check of REALmin, REALepsilon and REALmax (QH6011) holds for these constants
    var set = set_temp[Float64](qh, 2 * dimension)
    if tracing(qh, 1):
        fprintf(qh, 8082, ferr(qh).address, cformat("qh_maxmin: dim             min             max           width    nearzero  min-point  max-point\n"))
    var goodpointp = qh[].GOODpointp
    for k in range(Int(dimension)):
        var minimum: Ref[Float64]
        var maximum: Ref[Float64]
        if points == goodpointp:
            minimum = points + Int(dimension)
            maximum = minimum
        else:
            minimum = points
            maximum = points
        var point = points
        var pointtemp = points_end(qh, points, numpoints)
        while point < pointtemp:
            if point != goodpointp:
                if maximum[k] < point[k]:
                    maximum = point
                elif minimum[k] > point[k]:
                    minimum = point
            point = next_point(qh, point)
        if k == Int(dimension) - 1:
            qh[].MINlastcoord = minimum[k]
            qh[].MAXlastcoord = maximum[k]
        var maxcoord: Float64
        if qh[].SCALElast and k == Int(dimension) - 1:
            maxcoord = qh[].MAXabs_coord
        else:
            maxcoord = fmax_(maximum[k], -minimum[k])
            if goodpointp:
                var goodcoord = fmax_(goodpointp[k], -goodpointp[k])
                if maxcoord < goodcoord:
                    maxcoord = goodcoord
            var temp = maximum[k] - minimum[k]
            if qh[].MAXwidth < temp:
                qh[].MAXwidth = temp
        if qh[].MAXabs_coord < maxcoord:
            qh[].MAXabs_coord = maxcoord
        qh[].MAXsumcoord = qh[].MAXsumcoord + maxcoord
        set_append(qh, set, minimum)
        set_append(qh, set, maximum)
        # calculation of qh NEARzero is based on Golub & van Loan, 1983, Eq. 4.4-13 for "Gaussian
        # elimination with complete pivoting".  Golub & van Loan say that n^3 can be ignored and 10
        # be used in place of rho
        qh[].NEARzero[k] = 80 * qh[].MAXsumcoord * REALepsilon
        if tracing(qh, 1):
            fprintf(qh, 8106, ferr(qh).address, cformat("           %3d % 14.8e % 14.8e % 14.8e  %4.4e  p%-9d p%-d\n"), Int32(k), Float64(minimum[k]), Float64(maximum[k]), Float64(maximum[k] - minimum[k]), Float64(qh[].NEARzero[k]), Int32(pointid(qh, minimum)), Int32(pointid(qh, maximum)))
        if qh[].SCALElast and k == Int(dimension) - 1 and tracing(qh, 1):
            fprintf(qh, 8107, ferr(qh).address, cformat("           last coordinate scaled to (%4.4g, %4.4g), width %4.4e for option 'Qbb'\n"), Float64(qh[].MAXabs_coord - qh[].MAXwidth), Float64(qh[].MAXabs_coord), Float64(qh[].MAXwidth))
    if qh[].IStracing >= 1:
        printpoints(qh, ferr(qh), cstr("qh_maxmin: found the max and min points (by dim):"), set)
    return set


def maxouter(qh: Ref[QhT]) raises QhullFailure -> Float64:
    """qh_maxouter: the maximum distance from a facet to its outer plane (includes qh.DISTround)."""
    var dist = fmax_(qh[].max_outside, qh[].DISTround)
    dist += qh[].DISTround
    if tracing(qh, 4):
        fprintf(qh, 4012, ferr(qh).address, cformat("qh_maxouter: max distance from facet to outer plane is %4.4g, qh.max_outside is %4.4g\n"), Float64(dist), Float64(qh[].max_outside))
    return dist


def maxsimplex(qh: Ref[QhT], dim: Int32, maxpoints: Set[Float64], points: Ref[Float64], numpoints: Int32, mut simplex: Set[Float64]) raises QhullFailure:
    """qh_maxsimplex: extend *simplex to dim+1 points of maximum determinant, from maxpoints first and
    then from all points."""
    var nearzero = CBool(False)
    var maxnearzero: UInt32 = 0
    var minx: Ref[Float64] = None
    var maxx: Ref[Float64] = None
    var maxdet: Float64
    var prevdet: Float64
    var mincoord = REALmax
    var maxcoord = -REALmax
    var goodpointp = qh[].GOODpointp
    if qh[].MAXwidth <= 0.0:
        fprintf(qh, 6421, ferr(qh).address, cformat("qhull internal error (qh_maxsimplex): qh.MAXwidth required for qh_maxsimplex.  Used to estimate determinate\n"))
        errexit(qh, qh_ERRqhull)
    var sizinit = set_size(qh, simplex)
    if sizinit >= 2:
        maxdet = external_call["pow", Float64](qh[].MAXwidth, Float64(sizinit - 1))
    else:
        if set_size(qh, maxpoints) >= 2:
            for point in maxpoints:
                if maxcoord < point[0]:
                    maxcoord = point[0]
                    maxx = point
                if mincoord > point[0]:
                    mincoord = point[0]
                    minx = point
        else:
            var point = points
            var pointtemp = points_end(qh, points, numpoints)
            while point < pointtemp:
                if point != goodpointp:
                    if maxcoord < point[0]:
                        maxcoord = point[0]
                        maxx = point
                    if mincoord > point[0]:
                        mincoord = point[0]
                        minx = point
                point = next_point(qh, point)
        maxdet = maxcoord - mincoord
        _ = set_unique(qh, simplex, minx)
        if set_size(qh, simplex) < 2:
            _ = set_unique(qh, simplex, maxx)
        sizinit = set_size(qh, simplex)
        if sizinit < 2:
            joggle_restart(qh, "input has same x coordinate")
            if zval_(qh, Zsetplane) > hull_dim(qh) + 1:
                fprintf(qh, 6012, ferr(qh).address, cformat("qhull precision error (qh_maxsimplex for voronoi_center): %d points with the same x coordinate %4.4g\n"), Int32(set_size(qh, maxpoints) + numpoints), Float64(mincoord))
                errexit(qh, qh_ERRprec)
            else:
                fprintf(qh, 6013, ferr(qh).address, cformat("qhull input error: input is less than %d-dimensional since all points have the same x coordinate %4.4g\n"), Int32(hull_dim(qh)), Float64(mincoord))
                errexit(qh, qh_ERRinput)
    for ii in range(Int(sizinit), Int(dim) + 1):
        var i = Int32(ii)
        prevdet = maxdet
        var maxpoint: Ref[Float64] = None
        maxdet = -1.0
        for point in maxpoints:
            if not set_in(simplex, point) and point != maxpoint:
                # retests maxpoints if duplicate or multiple iterations
                var det = fabs_(detsimplex(qh, point, simplex, i, nearzero))
                if det > maxdet:
                    maxdet = det
                    maxpoint = point
                    maxnearzero = UInt32(Bool(nearzero))
        var maybe_falsenarrow = False
        var ratio = 1.0
        var targetdet = prevdet * qh[].MAXwidth
        var mindet = 10 * RATIOmaxsimplex * targetdet
        if maxdet > 0.0:
            ratio = guarded_div(maxdet, targetdet)
            if ratio < RATIOmaxsimplex:
                maybe_falsenarrow = True
        if not maxpoint or maxnearzero or maybe_falsenarrow:
            zinc_(qh, Zsearchpoints)
            if not maxpoint:
                if tracing(qh, 0):
                    fprintf(qh, 7, ferr(qh).address, cformat("qh_maxsimplex: searching all points for %d-th initial vertex, better than mindet %4.4g, targetdet %4.4g\n"), Int32(i + 1), Float64(mindet), Float64(targetdet))
            elif qh[].ALLpoints:
                if tracing(qh, 0):
                    fprintf(qh, 30, ferr(qh).address, cformat("qh_maxsimplex: searching all points ('Qs') for %d-th initial vertex, better than p%d det %4.4g, targetdet %4.4g, ratio %4.4g\n"), Int32(i + 1), Int32(pointid(qh, maxpoint)), Float64(maxdet), Float64(targetdet), Float64(ratio))
            elif maybe_falsenarrow:
                if tracing(qh, 0):
                    fprintf(qh, 17, ferr(qh).address, cformat("qh_maxsimplex: searching all points for %d-th initial vertex, better than p%d det %4.4g and mindet %4.4g, ratio %4.4g\n"), Int32(i + 1), Int32(pointid(qh, maxpoint)), Float64(maxdet), Float64(mindet), Float64(ratio))
            elif tracing(qh, 0):
                fprintf(qh, 8, ferr(qh).address, cformat("qh_maxsimplex: searching all points for %d-th initial vertex, better than p%d det %2.2g and mindet %4.4g, targetdet %4.4g\n"), Int32(i + 1), Int32(pointid(qh, maxpoint)), Float64(maxdet), Float64(mindet), Float64(targetdet))
            var point = points
            var pointtemp = points_end(qh, points, numpoints)
            while point < pointtemp:
                if point != goodpointp and not set_in(maxpoints, point) \
                        and not set_in(simplex, point):
                    var det = fabs_(detsimplex(qh, point, simplex, i, nearzero))
                    if det > maxdet:
                        maxdet = det
                        maxpoint = point
                        maxnearzero = UInt32(Bool(nearzero))
                        if not maxnearzero and not qh[].ALLpoints and maxdet > mindet:
                            break
                point = next_point(qh, point)
        if not maxpoint:
            fprintf(qh, 6014, ferr(qh).address, cformat("qhull internal error (qh_maxsimplex): not enough points available\n"))
            errexit(qh, qh_ERRqhull)
        set_append(qh, simplex, maxpoint)
        if tracing(qh, 1):
            fprintf(qh, 1002, ferr(qh).address, cformat("qh_maxsimplex: selected point p%d for %d`th initial vertex, det=%4.4g, targetdet=%4.4g, mindet=%4.4g\n"), Int32(pointid(qh, maxpoint)), Int32(i + 1), Float64(maxdet), Float64(prevdet * qh[].MAXwidth), Float64(mindet))


def minabsval(normal: Ref[Float64], dim: Int32) -> Float64:
    """qh_minabsval: the maximum absolute value of the coordinates (named as in qhull)."""
    var minval = 0.0
    var maxval = 0.0
    for k in range(Int(dim)):
        if maxval < normal[k]:
            maxval = normal[k]
        if minval > normal[k]:
            minval = normal[k]
    return fmax_(maxval, -minval)


def mindiff(vec_a: Ref[Float64], vec_b: Ref[Float64], dim: Int32) -> Int32:
    """qh_mindiff: the index of the smallest coordinate difference."""
    var mindiff = REALmax
    var mink: Int32 = 0
    for k in range(Int(dim)):
        var diff = vec_a[k] - vec_b[k]
        diff = fabs_(diff)
        if diff < mindiff:
            mindiff = diff
            mink = Int32(k)
    return mink


def orientoutside(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure -> Bool:
    """qh_orientoutside: flip the facet's hyperplane if qh.interior_point is above it."""
    var dist: Float64
    dist = distplane_value(qh, qh[].interior_point, facet)
    if dist > 0:
        var normal = facet[].normal
        for k in range(Int(hull_dim(qh)) - 1, -1, -1):
            normal[k] = -normal[k]
        facet[].offset = -facet[].offset
        return True
    return False


def outerinner(qh: Ref[QhT], facet: Ref[Facet], outerplane: Maybe[Float64], innerplane: Maybe[Float64]) raises QhullFailure:
    """qh_outerinner: the outer and inner planes of facet (or of all facets if NULL); either out
    pointer may be NULL."""
    if outerplane:
        if not facet or not qh[].maxoutdone:  # qh_MAXoutside is defined
            outerplane.value()[] = maxouter(qh)  # includes qh.DISTround
        else:
            outerplane.value()[] = facet[].maxoutside + qh[].DISTround
        if qh[].JOGGLEmax < REALmax / 2:
            outerplane.value()[] = outerplane.value()[]
                           + qh[].JOGGLEmax * sqrt(Float64(hull_dim(qh)))
    if innerplane:
        if facet:
            var dist: Float64
            var mindist = REALmax
            for vertex in facet[].vertices:
                zinc_(qh, Zdistio)
                dist = distplane_value(qh, vertex[].point, facet)
                if mindist > dist:
                    mindist = dist
            innerplane.value()[] = mindist - qh[].DISTround
        else:
            innerplane.value()[] = qh[].min_vertex - qh[].DISTround
        if qh[].JOGGLEmax < REALmax / 2:
            innerplane.value()[] = innerplane.value()[]
                           - qh[].JOGGLEmax * sqrt(Float64(hull_dim(qh)))


def pointdist(point1: Ref[Float64], point2: Ref[Float64], dim: Int32) -> Float64:
    """qh_pointdist: the distance between two points, or its square if dim < 0."""
    var dist = 0.0
    var n = Int(dim) if dim > 0 else Int(-dim)
    for k in range(n):
        var diff = point1[k] - point2[k]
        dist += diff * diff
    if dim > 0:
        return sqrt(dist)
    return dist


def printmatrix(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], rows: Ref[Ref[Float64]], numrow: Int32, numcol: Int32) raises QhullFailure:
    """qh_printmatrix: print a matrix with a title line."""
    fprintf(qh, 9001, fp.address, cformat("%s\n"), string.address)
    for i in range(Int(numrow)):
        var rowp = rows[i]
        for k in range(Int(numcol)):
            fprintf(qh, 9002, fp.address, cformat("%6.3g "), Float64(rowp[k]))
        fprintf(qh, 9003, fp.address, cformat("\n"))


def printpoints(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], points: Set[Float64]) raises QhullFailure:
    """qh_printpoints: print the point ids of a set, after an optional title."""
    if string:
        fprintf(qh, 9004, fp.address, cformat("%s"), string.address)
        for point in points:
            fprintf(qh, 9005, fp.address, cformat(" p%d"), Int32(pointid(qh, point)))
        fprintf(qh, 9006, fp.address, cformat("\n"))
    else:
        for point in points:
            fprintf(qh, 9007, fp.address, cformat(" %d"), Int32(pointid(qh, point)))
        fprintf(qh, 9008, fp.address, cformat("\n"))


def projectinput(qh: Ref[QhT]) raises QhullFailure:
    """qh_projectinput: drop the input dimensions with lower and upper bound 0 ('Qbk:0Bk:0'), add the
    Delaunay paraboloid coordinate, and the point at infinity for 'Qz'."""
    var input_dim = qh[].input_dim
    var newdim = input_dim
    var newnum = qh[].num_points
    var projectsize = input_dim + 1
    var project = mem_alloc[Int8](qh, projectsize)
    _ = external_call["memset", UInt64](project, Int32(0), UInt64(Int(projectsize)))
    var lower_bound = qh[].lower_bound
    var upper_bound = qh[].upper_bound
    var k = 0
    while k < Int(input_dim):  # skip Delaunay bound
        if lower_bound[k] == 0.0 and upper_bound[k] == 0.0:
            project[k] = -1
            newdim -= 1
        k += 1
    if qh[].DELAUNAY:
        project[k] = 1
        newdim += 1
        if qh[].ATinfinity:
            newnum += 1
    if newdim != hull_dim(qh):
        mem_free(qh, project, projectsize)
        fprintf(qh, 6015, ferr(qh).address, cformat("qhull internal error (qh_projectinput): dimension after projection %d != hull_dim %d\n"), Int32(newdim), Int32(hull_dim(qh)))
        errexit(qh, qh_ERRqhull)
    var newpoints = qh_malloc[Float64](UInt64(Int(newnum * newdim) * 8))
    qh[].temp_malloc = newpoints
    if not newpoints:
        mem_free(qh, project, projectsize)
        fprintf(qh, 6016, ferr(qh).address, cformat("qhull error: insufficient memory to project %d points\n"), Int32(qh[].num_points))
        errexit(qh, qh_ERRmem)
    # qh_projectpoints throws error if mismatched dimensions
    projectpoints(qh, project, input_dim + 1, qh[].first_point, qh[].num_points, input_dim,
                  newpoints, newdim)
    if tracing(qh, 1):
        fprintf(qh, 1003, ferr(qh).address, cformat("qh_projectinput: updating lower and upper_bound\n"))
    projectpoints(qh, project, input_dim + 1, lower_bound, 1, input_dim + 1, lower_bound, newdim + 1)
    projectpoints(qh, project, input_dim + 1, upper_bound, 1, input_dim + 1, upper_bound, newdim + 1)
    if qh[].HALFspace:
        if not qh[].feasible_point:
            mem_free(qh, project, projectsize)
            fprintf(qh, 6017, ferr(qh).address, cformat("qhull internal error (qh_projectinput): HALFspace defined without qh.feasible_point\n"))
            errexit(qh, qh_ERRqhull)
        projectpoints(qh, project, input_dim, qh[].feasible_point, 1, input_dim,
                      qh[].feasible_point, newdim)
    mem_free(qh, project, projectsize)
    if qh[].POINTSmalloc:
        qh_free(qh[].first_point)
    qh[].first_point = newpoints
    qh[].POINTSmalloc = True
    qh[].temp_malloc = None
    if qh[].DELAUNAY and qh[].ATinfinity:
        var hd = Int(hull_dim(qh))
        var num_points = Int(qh[].num_points)
        var coordp = qh[].first_point
        var infinity = coordp + hd * num_points
        var maxboloid = 0.0
        for j in range(hd - 1):
            infinity[j] = 0.0
        for _ in range(num_points):
            var paraboloid = 0.0
            for j in range(hd - 1):
                paraboloid += coordp[0] * coordp[0]
                infinity[j] = infinity[j] + coordp[0]
                coordp += 1
            coordp[] = paraboloid
            coordp += 1
            if maxboloid < paraboloid:
                maxboloid = paraboloid
        # coordp == infinity
        for _ in range(hd - 1):
            coordp[] = coordp[] / Float64(num_points)
            coordp += 1
        coordp[] = maxboloid * 1.1
        qh[].num_points = qh[].num_points + 1
        if tracing(qh, 0):
            fprintf(qh, 9, ferr(qh).address, cformat("qh_projectinput: projected points to paraboloid for Delaunay\n"))
    elif qh[].DELAUNAY:  # !qh->ATinfinity
        setdelaunay(qh, hull_dim(qh), qh[].num_points, qh[].first_point)


def projectpoints(qh: Ref[QhT], project: Ref[Int8], n: Int32, points: Ref[Float64], numpoints: Int32, dim: Int32,
                  newpoints: Ref[Float64], newdim: Int32) raises QhullFailure:
    """qh_projectpoints: project points of dim to newpoints of newdim by project[n] (-1 delete,
    0 keep, 1 add a 0 coordinate)."""
    var testdim = dim
    var oldk: Int32 = 0
    var newk: Int32 = 0
    for k in range(Int(n)):
        testdim += Int32(project[k])
    if testdim != newdim:
        fprintf(qh, 6018, ferr(qh).address, cformat("qhull internal error (qh_projectpoints): newdim %d should be %d after projection\n"), Int32(newdim), Int32(testdim))
        errexit(qh, qh_ERRqhull)
    for j in range(Int(n)):
        var pj = project[j]
        if pj == -1:
            oldk += 1
        else:
            var newp = newpoints + Int(newk)
            newk += 1
            var oldp: Ref[Float64]
            if pj == 1:
                if oldk >= dim:
                    continue
                oldp = points + Int(oldk)
            else:
                oldp = points + Int(oldk)
                oldk += 1
            for _ in range(Int(numpoints)):
                newp[] = oldp[]
                newp += Int(newdim)
                oldp += Int(dim)
        if oldk >= dim:
            break
    if tracing(qh, 1):
        fprintf(qh, 1004, ferr(qh).address, cformat("qh_projectpoints: projected %d points from dim %d to dim %d\n"), Int32(numpoints), Int32(dim), Int32(newdim))


def rotateinput(qh: Ref[QhT], rows: Ref[Ref[Float64]]) raises QhullFailure:
    """qh_rotateinput: rotate the input points by rows (copying them first if not qh_malloc'd)."""
    if not qh[].POINTSmalloc:
        qh[].first_point = copypoints(qh, qh[].first_point, qh[].num_points, hull_dim(qh))
        qh[].POINTSmalloc = True
    rotatepoints(qh, qh[].first_point, qh[].num_points, hull_dim(qh), rows)


def rotatepoints(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dim: Int32, rows: Ref[Ref[Float64]]) raises QhullFailure:
    """qh_rotatepoints: rotate the points by rows[dim][dim] (rows[dim] is scratch)."""
    if qh[].IStracing >= 1:
        printmatrix(qh, ferr(qh), cstr("qh_rotatepoints: rotate points by"), rows, dim, dim)
    var point = points
    for _ in range(Int(numpoints)):
        var newval = rows[Int(dim)]
        for i in range(Int(dim)):
            var rowi = rows[i]
            var sum = 0.0
            for k in range(Int(dim)):
                sum += rowi[k] * point[k]
            newval[i] = sum
        for k in range(Int(dim) - 1, -1, -1):
            point[k] = newval[k]
        point += Int(dim)


def scaleinput(qh: Ref[QhT]) raises QhullFailure:
    """qh_scaleinput: scale the input points to qh.lower_bound and qh.upper_bound."""
    if not qh[].POINTSmalloc:
        qh[].first_point = copypoints(qh, qh[].first_point, qh[].num_points, hull_dim(qh))
        qh[].POINTSmalloc = True
    scalepoints(qh, qh[].first_point, qh[].num_points, hull_dim(qh), qh[].lower_bound,
                qh[].upper_bound)


def scalelast(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dim: Int32, low: Float64, high: Float64,
              newhigh: Float64) raises QhullFailure:
    """qh_scalelast: scale the last coordinate from [low, high] to [0, newhigh]."""
    var nearzero = CBool(False)
    var newlow = 0.0
    if tracing(qh, 4):
        fprintf(qh, 4013, ferr(qh).address, cformat("qh_scalelast: scale last coordinate from [%2.2g, %2.2g] to [%2.2g, %2.2g]\n"), Float64(low), Float64(high), Float64(newlow), Float64(newhigh))
    qh[].last_low = low
    qh[].last_high = high
    qh[].last_newhigh = newhigh
    var scale = divzero(newhigh - newlow, high - low, qh[].MINdenom_1, nearzero)
    if nearzero:
        if qh[].DELAUNAY:
            fprintf(qh, 6019, ferr(qh).address, cformat("qhull input error (qh_scalelast): can not scale last coordinate to [%4.4g, %4.4g].  Input is cocircular or cospherical.   Use option 'Qz' to add a point at infinity.\n"), Float64(newlow), Float64(newhigh))
        else:
            fprintf(qh, 6020, ferr(qh).address, cformat("qhull input error (qh_scalelast): can not scale last coordinate to [%4.4g, %4.4g].  New bounds are too wide for compared to existing bounds [%4.4g, %4.4g] (width %4.4g)\n"), Float64(newlow), Float64(newhigh), Float64(low), Float64(high), Float64(high - low))
        errexit(qh, qh_ERRinput)
    var shift = newlow - low * scale
    var coordp = points + Int(dim - 1)
    for _ in range(Int(numpoints)):
        coordp[] = coordp[] * scale + shift
        coordp += Int(dim)


def scalepoints(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dim: Int32, newlows: Ref[Float64], newhighs: Ref[Float64]) raises QhullFailure:
    """qh_scalepoints: scale each coordinate to [newlows[k], newhighs[k]] (REALmax bounds are skipped)."""
    var nearzero = CBool(False)
    var stride = Int(dim)
    for k in range(Int(dim)):
        var newhigh = newhighs[k]
        var newlow = newlows[k]
        if newhigh > REALmax / 2 and newlow < -REALmax / 2:
            continue
        var low = REALmax
        var high = -REALmax
        var coordp = points + k
        for _ in range(Int(numpoints)):
            var c = coordp[]
            if low > c:
                low = c
            if high < c:
                high = c
            coordp += stride
        if newhigh > REALmax / 2:
            newhigh = high
        if newlow < -REALmax / 2:
            newlow = low
        if qh[].DELAUNAY and k == Int(dim) - 1 and newhigh < newlow:
            fprintf(qh, 6021, ferr(qh).address, cformat("qhull input error: 'Qb%d' or 'QB%d' inverts paraboloid since high bound %.2g < low bound %.2g\n"), Int32(k), Int32(k), Float64(newhigh), Float64(newlow))
            errexit(qh, qh_ERRinput)
        var scale = divzero(newhigh - newlow, high - low, qh[].MINdenom_1, nearzero)
        if nearzero:
            fprintf(qh, 6022, ferr(qh).address, cformat("qhull input error: %d'th dimension's new bounds [%2.2g, %2.2g] too wide for\nexisting bounds [%2.2g, %2.2g]\n"), Int32(k), Float64(newlow), Float64(newhigh), Float64(low), Float64(high))
            errexit(qh, qh_ERRinput)
        var shift = (newlow * high - low * newhigh) / (high - low)
        coordp = points + k
        for _ in range(Int(numpoints)):
            coordp[] = coordp[] * scale + shift
            coordp += stride
        var mincoord: Float64
        var maxcoord: Float64
        if newlow < newhigh:
            mincoord = newlow
            maxcoord = newhigh
        else:
            mincoord = newhigh
            maxcoord = newlow
        coordp = points + k
        for _ in range(Int(numpoints)):
            if coordp[] > maxcoord:  # because of roundoff error
                coordp[] = maxcoord
            if coordp[] < mincoord:
                coordp[] = mincoord
            coordp += stride
        if tracing(qh, 0):
            fprintf(qh, 10, ferr(qh).address, cformat("qh_scalepoints: scaled %d'th coordinate [%2.2g, %2.2g] to [%.2g, %.2g] for %d points by %2.2g and shifted %2.2g\n"), Int32(k), Float64(low), Float64(high), Float64(newlow), Float64(newhigh), Int32(numpoints), Float64(scale), Float64(shift))


def setdelaunay(qh: Ref[QhT], dim: Int32, count: Int32, points: Ref[Float64]) raises QhullFailure:
    """qh_setdelaunay: set the last coordinate of each point to the sum of squares of the others."""
    if tracing(qh, 0):
        fprintf(qh, 11, ferr(qh).address, cformat("qh_setdelaunay: project %d points to paraboloid for Delaunay triangulation\n"), Int32(count))
    var coordp = points
    for _ in range(Int(count)):
        var c = coordp[]
        coordp += 1
        var paraboloid = c * c
        for _ in range(Int(dim) - 2):
            c = coordp[]
            coordp += 1
            paraboloid += c * c
        coordp[] = paraboloid
        coordp += 1
    if qh[].last_low < REALmax / 2:
        scalelast(qh, points, count, dim, qh[].last_low, qh[].last_high, qh[].last_newhigh)


def sethalfspace(qh: Ref[QhT], dim: Int32, coords: Ref[Float64], mut nextp: Ref[Float64], normal: Ref[Float64], offset: Ref[Float64],
                 feasible: Ref[Float64]) raises QhullFailure -> Bool:
    """qh_sethalfspace: the dual point of the halfspace [normal, *offset] about feasible; False if
    feasible is not clearly inside."""
    var dist = offset[]
    var ok = True
    for k in range(Int(dim)):
        dist += normal[k] * feasible[k]
    if dist > 0:
        ok = False
    elif dist < -qh[].MINdenom:
        for k in range(Int(dim)):
            coords[k] = normal[k] / -dist
    else:
        var zerodiv = CBool(False)
        for k in range(Int(dim)):
            coords[k] = divzero(normal[k], -dist, qh[].MINdenom_1, zerodiv)
            if zerodiv:
                ok = False
                break
    if ok:
        nextp = coords + Int(dim)
        if qh[].IStracing >= 4:
            fprintf(qh, 8021, ferr(qh).address, cformat("qh_sethalfspace: halfspace at offset %6.2g to point: "), Float64(offset[]))
            for k in range(Int(dim)):
                fprintf(qh, 8022, ferr(qh).address, cformat(" %6.2g"), Float64(coords[k]))
            fprintf(qh, 8023, ferr(qh).address, cformat("\n"))
        return True
    # LABELerroroutside
    fprintf(qh, 6023, ferr(qh).address, cformat("qhull input error: feasible point is not clearly inside halfspace\nfeasible point: "))
    for k in range(Int(dim)):
        fprintf(qh, 8024, ferr(qh).address, cformat(REAL_1), Float64(feasible[k]))
    fprintf(qh, 8025, ferr(qh).address, cformat("\n     halfspace: "))
    for k in range(Int(dim)):
        fprintf(qh, 8026, ferr(qh).address, cformat(REAL_1), Float64(normal[k]))
    fprintf(qh, 8027, ferr(qh).address, cformat("\n     at offset: "))
    fprintf(qh, 8028, ferr(qh).address, cformat(REAL_1), Float64(offset[]))
    fprintf(qh, 8029, ferr(qh).address, cformat(" and distance: "))
    fprintf(qh, 8030, ferr(qh).address, cformat(REAL_1), Float64(dist))
    fprintf(qh, 8031, ferr(qh).address, cformat("\n"))
    return False


def sethalfspace_all(qh: Ref[QhT], dim: Int32, count: Int32, halfspaces: Ref[Float64], feasible: Ref[Float64]) raises QhullFailure -> Ref[Float64]:
    """qh_sethalfspace_all: the qh_malloc'd dual points of count halfspaces about feasible."""
    if tracing(qh, 0):
        fprintf(qh, 12, ferr(qh).address, cformat("qh_sethalfspace_all: compute dual for halfspace intersection\n"))
    var newdim = dim - 1
    var newpoints = qh_malloc[Float64](UInt64(Int(count * newdim) * 8))
    if not newpoints:
        fprintf(qh, 6024, ferr(qh).address, cformat("qhull error: insufficient memory to compute dual of %d halfspaces\n"), Int32(count))
        errexit(qh, qh_ERRmem)
    var coordp = newpoints
    var normalp = halfspaces
    for i in range(Int(count)):
        var offsetp = normalp + Int(newdim)
        if not sethalfspace(qh, newdim, coordp, coordp, normalp, offsetp, feasible):
            qh_free(newpoints)  # feasible is not inside halfspace as reported by qh_sethalfspace
            fprintf(qh, 8032, ferr(qh).address, cformat("The halfspace was at index %d\n"), Int32(i))
            errexit(qh, qh_ERRinput)
        normalp = offsetp + 1
    return newpoints


def sharpnewfacets(qh: Ref[QhT]) raises QhullFailure -> Bool:
    """qh_sharpnewfacets: True if the new facets' normals lie in different quadrants."""
    var issharp = False
    var hd = Int(hull_dim(qh))
    var quadrant = mem_alloc[CBool](qh, Int32(hd * 4))
    var newfacet_list = qh[].newfacet_list
    var facet = newfacet_list
    while facet and facet[].next:
        var normal = facet[].normal
        if facet == newfacet_list:
            for k in range(hd - 1, -1, -1):
                quadrant[k] = normal[k] > 0
        else:
            for k in range(hd - 1, -1, -1):
                if Bool(quadrant[k]) != (normal[k] > 0):
                    issharp = True
                    break
        if issharp:
            break
        facet = facet[].next
    mem_free(qh, quadrant, Int32(hd * 4))
    if tracing(qh, 3):
        fprintf(qh, 3001, ferr(qh).address, cformat("qh_sharpnewfacets: %d\n"), Int32(issharp))
    return issharp


def vertex_bestdist(qh: Ref[QhT], vertices: Set[Vertex]) raises QhullFailure -> Float64:
    """qh_vertex_bestdist: the minimum distance between two vertices of the set."""
    var vertex = Ref[Vertex]()
    var vertex2 = Ref[Vertex]()
    return vertex_bestdist2(qh, vertices, vertex, vertex2)


def vertex_bestdist2(qh: Ref[QhT], vertices: Set[Vertex], mut vertexp: Ref[Vertex], mut vertexp2: Ref[Vertex]) raises QhullFailure -> Float64:
    """qh_vertex_bestdist2: the minimum distance between two vertices of the set, and the pair."""
    var bestvertex: Ref[Vertex] = None
    var bestvertex2: Ref[Vertex] = None
    var bestdist = REALmax
    var vertex_n = set_size(qh, vertices)
    for vertex_i in range(Int(vertex_n)):
        var vertex = vertices[Int(Int32(vertex_i))]
        for k in range(vertex_i + 1, Int(vertex_n)):
            var vertexA = vertices[Int(Int32(k))]
            var dist = pointdist(vertex[].point, vertexA[].point, -hull_dim(qh))
            if dist < bestdist:
                bestdist = dist
                bestvertex = vertex
                bestvertex2 = vertexA
    vertexp = bestvertex
    vertexp2 = bestvertex2
    return sqrt(bestdist)


def voronoi_center(qh: Ref[QhT], dim: Int32, points: Set[Float64]) raises QhullFailure -> Ref[Float64]:
    """qh_voronoi_center: the Voronoi center (qh_memalloc'd, qh.center_size) of a simplex of dim+1
    points, chosen by qh_maxsimplex if points has more."""
    var center = mem_alloc[Float64](qh, qh[].center_size)
    var size = set_size(qh, points)
    var simplex = points
    if size == dim + 1:
        pass
    elif size < dim + 1:
        mem_free(qh, center, qh[].center_size)
        fprintf(qh, 6025, ferr(qh).address, cformat("qhull internal error (qh_voronoi_center):  need at least %d points to construct a Voronoi center\n"), Int32(dim + 1))
        errexit(qh, qh_ERRqhull)
    else:
        simplex = set_temp[Float64](qh, dim + 1)
        maxsimplex(qh, dim, points, None, 0, simplex)
    var point0 = simplex[0]
    var gmcoord = qh[].gm_matrix
    var gm_row = qh[].gm_row
    for k in range(Int(dim)):
        gm_row[k] = gmcoord
        for point in simplex:
            if point != point0:
                gmcoord[] = point[k] - point0[k]
                gmcoord += 1
    var sum2row = gmcoord
    for i in range(Int(dim)):
        var sum2 = 0.0
        for k in range(Int(dim)):
            var diff = gm_row[k][i]
            sum2 += diff * diff
        gmcoord[] = sum2
        gmcoord += 1
    var nearzero = CBool(False)
    var infinite = CBool(False)
    var det = determinant(qh, gm_row, dim, nearzero)
    var factor = divzero(0.5, det, qh[].MINdenom, infinite)
    if infinite:
        for k in range(Int(dim) - 1, -1, -1):
            center[k] = qh_INFINITE
        if qh[].IStracing != 0:
            printpoints(qh, ferr(qh), cstr("qh_voronoi_center: at infinity for "), simplex)
    else:
        for i in range(Int(dim)):
            gmcoord = qh[].gm_matrix
            var sum2p = sum2row
            for k in range(Int(dim)):
                gm_row[k] = gmcoord
                if k == i:
                    for _ in range(Int(dim)):
                        gmcoord[] = sum2p[]
                        gmcoord += 1
                        sum2p += 1
                else:
                    for point in simplex:
                        if point != point0:
                            gmcoord[] = point[k] - point0[k]
                            gmcoord += 1
            center[i] = determinant(qh, gm_row, dim, nearzero) * factor + point0[i]
        if qh[].IStracing >= 3:
            fprintf(qh, 3061, ferr(qh).address, cformat("qh_voronoi_center: det %2.2g factor %2.2g "), Float64(det), Float64(factor))
            # qh_printmatrix(qh, qh->ferr, "center:", &center, 1, dim)
            fprintf(qh, 9001, ferr(qh).address, cformat("%s\n"), cformat("center:"))
            for k in range(Int(dim)):
                fprintf(qh, 9002, ferr(qh).address, cformat("%6.3g "), Float64(center[k]))
            fprintf(qh, 9003, ferr(qh).address, cformat("\n"))
            if qh[].IStracing >= 5:
                printpoints(qh, ferr(qh), cstr("points"), simplex)
                for point in simplex:
                    fprintf(qh, 8034, ferr(qh).address, cformat("p%d dist %.2g, "), Int32(pointid(qh, point)), Float64(pointdist(point, center, dim)))
                fprintf(qh, 8035, ferr(qh).address, cformat("\n"))
    if simplex != points:
        set_tempfree(qh, simplex)
    return center
