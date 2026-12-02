# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Determinants, roundoff, transforms, facet area and Voronoi centers (geom2_r.c)."""
from cstdio import cptr, cformat
from qhull_errors import QhullFailure
from std.collections import Array
from std.ffi import external_call
from std.math import sqrt
from raw import guarded_div, load, store
from qhull import cstr, errexit, f64, fprintf, i32, ptr, set_f64, set_i32, set_ptr, set_u32, u32, \
    flag, set_flag, out_ptr, out_at, out_addr, RealOut, BoolOut, SetOut, qh_free, qh_malloc
from qhull_layout import *
from qhull_libqhull import joggle_restart
from qhull_global import option, opt_r
from qhull_geom import REAL_1, coord, det2_, det3_, distplane_value, fabs_, facet_id, ferr, first_, fmax_, gausselim, \
    getcentrum, is_true, next_visit_id, pointid, row, set_coord
from qhull_mem import mem_alloc, mem_free
from qhull_poly import appendfacet, bool_u32, removefacet, tracing, vertex_id, vgetid_
from qhull_poly2 import AS_CENTRUM
from qhull_random import RANDOM_MAX, rand, random_int
from qhull_set import elem, set_append, set_in, set_size, set_temp, set_tempfree, set_unique
from qhull_stat import wadd_, wmax_, wmin_, zinc_, zval_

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
def hull_dim(qh: UInt64) -> Int32:
    return i32(qh, QH_hull_dim)


@inline(.always)
def next_point(qh: UInt64, point: UInt64) -> UInt64:
    """point += qh->hull_dim (the step of FORALLpoint_)."""
    return point + UInt64(Int(hull_dim(qh)) * 8)


@inline(.always)
def points_end(qh: UInt64, points: UInt64, numpoints: Int32) -> UInt64:
    """points + qh->hull_dim * numpoints (the bound of FORALLpoint_)."""
    return points + UInt64(Int(hull_dim(qh) * numpoints) * 8)


# --- geom2_r.c ---

def copypoints(qh: UInt64, points: UInt64, numpoints: Int32, dimension: Int32) raises QhullFailure -> UInt64:
    """qh_copypoints: a qh_malloc'd copy of the points."""
    var size = numpoints * dimension * 8
    var newpoints = qh_malloc(UInt64(Int(size)))
    if not newpoints:
        fprintf(qh, 6004, cptr(ferr(qh)), cformat("qhull error: insufficient memory to copy %d points\n"), Int32(numpoints))
        errexit(qh, qh_ERRmem)
    _ = external_call["memcpy", UInt64](newpoints, points, UInt64(Int(size)))
    return newpoints


def crossproduct(dim: Int32, vec_a: UInt64, vec_b: UInt64, vec_c: UInt64):
    """qh_crossproduct: vec_c = vec_a x vec_b (3-d only)."""
    if dim == 3:
        set_coord(vec_c, 0, det2_(coord(vec_a, 1), coord(vec_a, 2), coord(vec_b, 1), coord(vec_b, 2)))
        set_coord(vec_c, 1, -det2_(coord(vec_a, 0), coord(vec_a, 2), coord(vec_b, 0), coord(vec_b, 2)))
        set_coord(vec_c, 2, det2_(coord(vec_a, 0), coord(vec_a, 1), coord(vec_b, 0), coord(vec_b, 1)))


def determinant(qh: UInt64, rows: UInt64, dim: Int32, nearzero_out: BoolOut) raises QhullFailure -> Float64:
    """qh_determinant: the determinant of a square matrix (rows are overwritten for dim > 3)."""
    var nearzero = out_addr(nearzero_out)
    var det = 0.0
    store[UInt32](nearzero, 0)
    if dim < 2:
        fprintf(qh, 6005, cptr(ferr(qh)), cformat("qhull internal error (qh_determinate): only implemented for dimension >= 2\n"))
        errexit(qh, qh_ERRqhull)
    elif dim == 2:
        var r0 = row(rows, 0)
        var r1 = row(rows, 1)
        det = det2_(coord(r0, 0), coord(r0, 1), coord(r1, 0), coord(r1, 1))
        if fabs_(det) < 10 * coord(ptr(qh, QH_NEARzero), 1):
            store[UInt32](nearzero, 1)
    elif dim == 3:
        var r0 = row(rows, 0)
        var r1 = row(rows, 1)
        var r2 = row(rows, 2)
        det = det3_(coord(r0, 0), coord(r0, 1), coord(r0, 2), coord(r1, 0), coord(r1, 1), coord(r1, 2),
                    coord(r2, 0), coord(r2, 1), coord(r2, 2))
        if fabs_(det) < 10 * coord(ptr(qh, QH_NEARzero), 2):
            store[UInt32](nearzero, 1)
    else:
        var sign = Array[UInt32, 1](fill=0)
        gausselim(qh, rows, dim, dim, out_ptr(sign), nearzero_out)  # if nearzero, diagonal still ok
        det = 1.0
        for i in range(Int(dim) - 1, -1, -1):
            det *= coord(row(rows, i), i)
        if sign[0]:
            det = -det
    return det


def detjoggle(qh: UInt64, points: UInt64, numpoints: Int32, dimension: Int32) raises QhullFailure -> Float64:
    """qh_detjoggle: the default joggle for 'QJ', from the roundoff error of the input."""
    var dround: Float64
    var maxabs = -REALmax
    var sumabs = 0.0
    var maxwidth = 0.0
    if is_true(qh, QH_SETroundoff):
        dround = f64(qh, QH_DISTround)  # 'En'
    else:
        for k in range(Int(dimension)):
            var abscoord: Float64
            if is_true(qh, QH_SCALElast) and k == Int(dimension) - 1:
                abscoord = maxwidth
            elif is_true(qh, QH_DELAUNAY) and k == Int(dimension) - 1:  # will qh_setdelaunay()
                abscoord = 2 * maxabs * maxabs
            else:
                var maxcoord = -REALmax
                var mincoord = REALmax
                var point = points
                var pointtemp = points_end(qh, points, numpoints)
                while point < pointtemp:
                    if maxcoord < coord(point, k):
                        maxcoord = coord(point, k)
                    if mincoord > coord(point, k):
                        mincoord = coord(point, k)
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
        fprintf(qh, 2001, cptr(ferr(qh)), cformat("qh_detjoggle: joggle=%2.2g maxwidth=%2.2g\n"), Float64(joggle), Float64(maxwidth))
    return joggle


def detmaxoutside(qh: UInt64) raises QhullFailure:
    """qh_detmaxoutside: qh.MAXoutside, the maximum distance of a point above a facet."""
    var maxoutside = fmax_(f64(qh, QH_max_outside), f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround))
    if maxoutside < f64(qh, QH_MINoutside):
        maxoutside = f64(qh, QH_MINoutside)
    set_f64(qh, QH_MAXoutside, maxoutside)
    if tracing(qh, 3):
        fprintf(qh, 3056, cptr(ferr(qh)), cformat("qh_detmaxoutside: MAXoutside %2.2g from qh.max_outside %2.2g, ONEmerge %2.2g, MINoutside %2.2g, DISTround %2.2g\n"), Float64(f64(qh, QH_MAXoutside)), Float64(f64(qh, QH_max_outside)), Float64(f64(qh, QH_ONEmerge)), Float64(f64(qh, QH_MINoutside)), Float64(f64(qh, QH_DISTround)))


def detroundoff(qh: UInt64) raises QhullFailure:
    """qh_detroundoff: the roundoff errors and the merge, visibility and coplanarity thresholds."""
    opt_r(qh, "_max-width", QH_MAXwidth)
    var hd = Float64(hull_dim(qh))
    if not is_true(qh, QH_SETroundoff):
        set_f64(qh, QH_DISTround, distround(qh, hull_dim(qh), f64(qh, QH_MAXabs_coord), f64(qh, QH_MAXsumcoord)))
        opt_r(qh, "Error-roundoff", QH_DISTround)
    set_f64(qh, QH_MINdenom, f64(qh, QH_MINdenom_1) * f64(qh, QH_MAXabs_coord))
    set_f64(qh, QH_MINdenom_1_2, sqrt(f64(qh, QH_MINdenom_1) * hd))  # if will be normalized
    set_f64(qh, QH_MINdenom_2, f64(qh, QH_MINdenom_1_2) * f64(qh, QH_MAXabs_coord))  # for inner product
    set_f64(qh, QH_ANGLEround, 1.01 * hd * REALepsilon)
    if is_true(qh, QH_RANDOMdist):
        set_f64(qh, QH_ANGLEround, f64(qh, QH_ANGLEround) + f64(qh, QH_RANDOMfactor))
        if tracing(qh, 4):
            fprintf(qh, 4096, cptr(ferr(qh)), cformat("qh_detroundoff: increase qh.ANGLEround by option 'R%2.2g'\n"), Float64(f64(qh, QH_RANDOMfactor)))
    if f64(qh, QH_premerge_cos) < REALmax / 2:
        set_f64(qh, QH_premerge_cos, f64(qh, QH_premerge_cos) - f64(qh, QH_ANGLEround))
        if is_true(qh, QH_RANDOMdist):
            opt_r(qh, "Angle-premerge-with-random", QH_premerge_cos)
    if f64(qh, QH_postmerge_cos) < REALmax / 2:
        set_f64(qh, QH_postmerge_cos, f64(qh, QH_postmerge_cos) - f64(qh, QH_ANGLEround))
        if is_true(qh, QH_RANDOMdist):
            opt_r(qh, "Angle-postmerge-with-random", QH_postmerge_cos)
    set_f64(qh, QH_premerge_centrum, f64(qh, QH_premerge_centrum) + 2 * f64(qh, QH_DISTround))  # centrum and distplane_value
    set_f64(qh, QH_postmerge_centrum, f64(qh, QH_postmerge_centrum) + 2 * f64(qh, QH_DISTround))
    if is_true(qh, QH_RANDOMdist) and (is_true(qh, QH_MERGEexact) or is_true(qh, QH_PREmerge)):
        opt_r(qh, "Centrum-premerge-with-random", QH_premerge_centrum)
    if is_true(qh, QH_RANDOMdist) and is_true(qh, QH_POSTmerge):
        opt_r(qh, "Centrum-postmerge-with-random", QH_postmerge_centrum)
    # ONEmerge, the max vertex offset for merging simplicial facets
    var maxangle = 1.0
    if maxangle > f64(qh, QH_premerge_cos):
        maxangle = f64(qh, QH_premerge_cos)
    if maxangle > f64(qh, QH_postmerge_cos):
        maxangle = f64(qh, QH_postmerge_cos)
    # max diameter * sin theta + DISTround for vertex to its hyperplane
    set_f64(qh, QH_ONEmerge, sqrt(hd) * f64(qh, QH_MAXwidth) * sqrt(1.0 - maxangle * maxangle)
            + f64(qh, QH_DISTround))
    var maxrho = hd * f64(qh, QH_premerge_centrum) + f64(qh, QH_DISTround)
    if f64(qh, QH_ONEmerge) < maxrho:
        set_f64(qh, QH_ONEmerge, maxrho)
    maxrho = hd * f64(qh, QH_postmerge_centrum) + f64(qh, QH_DISTround)
    if f64(qh, QH_ONEmerge) < maxrho:
        set_f64(qh, QH_ONEmerge, maxrho)
    if is_true(qh, QH_MERGING):
        opt_r(qh, "_one-merge", QH_ONEmerge)
    set_f64(qh, QH_NEARinside, f64(qh, QH_ONEmerge) * RATIOnearinside)  # only used if qh->KEEPnearinside
    if f64(qh, QH_JOGGLEmax) < REALmax / 2 and (is_true(qh, QH_KEEPcoplanar) or is_true(qh, QH_KEEPinside)):
        set_u32(qh, QH_KEEPnearinside, 1)  # adjust qh.NEARinside for joggle
        var maxdist = sqrt(hd) * f64(qh, QH_JOGGLEmax) + f64(qh, QH_DISTround)
        maxdist = 2 * maxdist  # vertex and coplanar point can joggle in opposite directions
        if f64(qh, QH_NEARinside) < maxdist:  # must agree with qh_nearcoplanar()
            set_f64(qh, QH_NEARinside, maxdist)
    if is_true(qh, QH_KEEPnearinside):
        opt_r(qh, "_near-inside", QH_NEARinside)
    if f64(qh, QH_JOGGLEmax) < f64(qh, QH_DISTround):
        fprintf(qh, 6006, cptr(ferr(qh)), cformat("qhull option error: the joggle for 'QJn', %.2g, is below roundoff for distance computations, %.2g\n"), Float64(f64(qh, QH_JOGGLEmax)), Float64(f64(qh, QH_DISTround)))
        errexit(qh, qh_ERRinput)
    if f64(qh, QH_MINvisible) > REALmax / 2:
        if not is_true(qh, QH_MERGING):
            set_f64(qh, QH_MINvisible, f64(qh, QH_DISTround))
        elif hull_dim(qh) <= 3:
            set_f64(qh, QH_MINvisible, f64(qh, QH_premerge_centrum))
        else:
            set_f64(qh, QH_MINvisible, COPLANARratio * f64(qh, QH_premerge_centrum))
        if is_true(qh, QH_APPROXhull) and f64(qh, QH_MINvisible) > f64(qh, QH_MINoutside):
            set_f64(qh, QH_MINvisible, f64(qh, QH_MINoutside))
        opt_r(qh, "Visible-distance", QH_MINvisible)
    if f64(qh, QH_MAXcoplanar) > REALmax / 2:
        set_f64(qh, QH_MAXcoplanar, f64(qh, QH_MINvisible))
        opt_r(qh, "U-max-coplanar", QH_MAXcoplanar)
    if not is_true(qh, QH_APPROXhull):  # user may specify qh->MINoutside
        set_f64(qh, QH_MINoutside, 2 * f64(qh, QH_MINvisible))
        if f64(qh, QH_premerge_cos) < REALmax / 2:
            var minoutside = (1 - f64(qh, QH_premerge_cos)) * f64(qh, QH_MAXabs_coord)
            if f64(qh, QH_MINoutside) < minoutside:
                set_f64(qh, QH_MINoutside, minoutside)
        opt_r(qh, "Width-outside", QH_MINoutside)
    set_f64(qh, QH_WIDEfacet, f64(qh, QH_MINoutside))
    if f64(qh, QH_WIDEfacet) < WIDEcoplanar * f64(qh, QH_MAXcoplanar):
        set_f64(qh, QH_WIDEfacet, WIDEcoplanar * f64(qh, QH_MAXcoplanar))
    if f64(qh, QH_WIDEfacet) < WIDEcoplanar * f64(qh, QH_MINvisible):
        set_f64(qh, QH_WIDEfacet, WIDEcoplanar * f64(qh, QH_MINvisible))
    opt_r(qh, "_wide-facet", QH_WIDEfacet)
    if f64(qh, QH_MINvisible) > f64(qh, QH_MINoutside) + 3 * REALepsilon and not is_true(qh, QH_BESToutside) \
            and not is_true(qh, QH_FORCEoutput):
        fprintf(qh, 7001, cptr(ferr(qh)), cformat("qhull input warning: minimum visibility V%.2g is greater than \nminimum outside W%.2g.  Flipped facets are likely.\n"), Float64(f64(qh, QH_MINvisible)), Float64(f64(qh, QH_MINoutside)))
    set_f64(qh, QH_max_vertex, f64(qh, QH_DISTround))
    set_f64(qh, QH_min_vertex, -f64(qh, QH_DISTround))
    # numeric constants reported in printsummary
    detmaxoutside(qh)


def detsimplex(qh: UInt64, apex: UInt64, points: UInt64, dim: Int32, nearzero_out: BoolOut) raises QhullFailure -> Float64:
    """qh_detsimplex: the determinant of the simplex of apex and the first dim points (in qh.gm_matrix)."""
    zinc_(qh, Zdetsimplex)
    var gmcoord = ptr(qh, QH_gm_matrix)
    var rows = ptr(qh, QH_gm_row)
    var i: Int32 = 0
    var pointp = first_(points)
    while pointp and load[UInt64](pointp):
        var point = load[UInt64](pointp)
        pointp += 8
        if i == dim:
            break
        store[UInt64](rows + UInt64(Int(i) * 8), gmcoord)
        i += 1
        for k in range(Int(dim)):
            store[Float64](gmcoord, coord(point, k) - coord(apex, k))
            gmcoord += 8
    if i < dim:
        fprintf(qh, 6007, cptr(ferr(qh)), cformat("qhull internal error (qh_detsimplex): #points %d < dimension %d\n"), Int32(i), Int32(dim))
        errexit(qh, qh_ERRqhull)
    var det = determinant(qh, rows, dim, nearzero_out)
    if tracing(qh, 2):
        fprintf(qh, 2002, cptr(ferr(qh)), cformat("qh_detsimplex: det=%2.2g for point p%d, dim %d, nearzero? %d\n"), Float64(det), Int32(pointid(qh, apex)), Int32(dim), Int32(load[UInt32](out_addr(nearzero_out))))
    return det


def distnorm(dim: Int32, point: UInt64, normal: UInt64, offsetp: RealOut) -> Float64:
    """qh_distnorm: the distance from point to the hyperplane normal, *offsetp."""
    var dist = offsetp[]
    for k in range(Int(dim)):
        dist += coord(point, k) * coord(normal, k)
    return dist


def distround(qh: UInt64, dimension: Int32, maxabs: Float64, maxsumabs: Float64) raises QhullFailure -> Float64:
    """qh_distround: the maximum roundoff error for a distance computation."""
    var maxdistsum = sqrt(Float64(dimension)) * maxabs
    if maxdistsum > maxsumabs:
        maxdistsum = maxsumabs
    var maxround = REALepsilon * (Float64(dimension) * maxdistsum * 1.01 + maxabs)  # adds maxabs for offset
    if is_true(qh, QH_RANDOMdist):
        var delta = f64(qh, QH_RANDOMfactor) * maxabs
        maxround += delta
        if tracing(qh, 4):
            fprintf(qh, 4092, cptr(ferr(qh)), cformat("qh_distround: increase roundoff by random delta %2.2g for option 'R%2.2g'\n"), Float64(delta), Float64(f64(qh, QH_RANDOMfactor)))
    if tracing(qh, 4):
        fprintf(qh, 4008, cptr(ferr(qh)), cformat("qh_distround: %2.2g, maxabs %2.2g, maxsumabs %2.2g, maxdistsum %2.2g\n"), Float64(maxround), Float64(maxabs), Float64(maxsumabs), Float64(maxdistsum))
    return maxround


def divzero(numer: Float64, denom: Float64, mindenom1: Float64, zerodiv_out: BoolOut) -> Float64:
    """qh_divzero: numer/denom, or 0.0 with *zerodiv set if the quotient would be too large."""
    var zerodiv = out_addr(zerodiv_out)
    if numer < mindenom1 and numer > -mindenom1:
        var numerx = fabs_(numer)
        var denomx = fabs_(denom)
        if numerx < denomx:
            store[UInt32](zerodiv, 0)
            return numer / denom
        else:
            store[UInt32](zerodiv, 1)
            return 0.0
    var temp = denom / numer
    if temp > mindenom1 or temp < -mindenom1:
        store[UInt32](zerodiv, 0)
        return numer / denom
    else:
        store[UInt32](zerodiv, 1)
        return 0.0


def facetarea(qh: UInt64, facet: UInt64) raises QhullFailure -> Float64:
    """qh_facetarea: the area of a facet (projected area for Delaunay)."""
    var area = 0.0
    if flag(facet, FACET_simplicial_BIT):
        var apex = load[UInt64](first_(ptr(facet, FACET_vertices)))
        area = facetarea_simplex(qh, hull_dim(qh), ptr(apex, VERTEX_point), ptr(facet, FACET_vertices), apex,
                                 bool_u32(flag(facet, FACET_toporient_BIT)), ptr(facet, FACET_normal),
                                 facet + UInt64(FACET_offset))
    else:
        var centrum: UInt64
        if i32(qh, QH_CENTERtype) == AS_CENTRUM:
            centrum = ptr(facet, FACET_center)
        else:
            centrum = getcentrum(qh, facet)
        var ridgep = first_(ptr(facet, FACET_ridges))
        while ridgep and load[UInt64](ridgep):
            var ridge = load[UInt64](ridgep)
            ridgep += 8
            area += facetarea_simplex(qh, hull_dim(qh), centrum, ptr(ridge, RIDGE_vertices), 0,
                                      bool_u32(ptr(ridge, RIDGE_top) == facet), ptr(facet, FACET_normal),
                                      facet + UInt64(FACET_offset))
        if i32(qh, QH_CENTERtype) != AS_CENTRUM:
            mem_free(qh, centrum, i32(qh, QH_normal_size))
    if flag(facet, FACET_upperdelaunay_BIT) and is_true(qh, QH_DELAUNAY):
        area = -area  # the normal should be [0,...,1]
    if tracing(qh, 4):
        fprintf(qh, 4009, cptr(ferr(qh)), cformat("qh_facetarea: f%d area %2.2g\n"), Int32(facet_id(facet)), Float64(area))
    return area


def facetarea_simplex(qh: UInt64, dim: Int32, apex: UInt64, vertices: UInt64, notvertex: UInt64,
                      toporient: UInt32, normal: UInt64, offset: UInt64) raises QhullFailure -> Float64:
    """qh_facetarea_simplex: the area of the simplex of apex and a base of vertices, projected to
    the plane [normal, *offset] (in qh.gm_matrix)."""
    var gmcoord = ptr(qh, QH_gm_matrix)
    var rows = ptr(qh, QH_gm_row)
    var i: Int32 = 0
    var vertexp = first_(vertices)
    while vertexp and load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        if vertex == notvertex:
            continue
        store[UInt64](rows + UInt64(Int(i) * 8), gmcoord)
        i += 1
        var point = ptr(vertex, VERTEX_point)
        if notvertex:
            for k in range(Int(dim)):
                store[Float64](gmcoord, coord(point, k) - coord(apex, k))
                gmcoord += 8
        else:
            var dist = load[Float64](offset)
            for k in range(Int(dim)):
                dist += coord(point, k) * coord(normal, k)
            if dist < -f64(qh, QH_WIDEfacet):
                zinc_(qh, Znoarea)
                return 0.0
            for k in range(Int(dim)):
                store[Float64](gmcoord, (coord(point, k) - dist * coord(normal, k)) - coord(apex, k))
                gmcoord += 8
    if i != dim - 1:
        fprintf(qh, 6008, cptr(ferr(qh)), cformat("qhull internal error (qh_facetarea_simplex): #points %d != dim %d -1\n"), Int32(i), Int32(dim))
        errexit(qh, qh_ERRqhull)
    store[UInt64](rows + UInt64(Int(i) * 8), gmcoord)
    if is_true(qh, QH_DELAUNAY):
        for j in range(Int(dim) - 1):
            set_coord(row(rows, j), Int(dim) - 1, 0.0)
        for _ in range(Int(dim)):
            store[Float64](gmcoord, 0.0)
            gmcoord += 8
        set_coord(row(rows, Int(dim) - 1), Int(dim) - 1, -1.0)
    else:
        for k in range(Int(dim)):
            store[Float64](gmcoord, coord(normal, k))
            gmcoord += 8
    zinc_(qh, Zdetfacetarea)
    var nearzero = Array[UInt32, 1](fill=0)
    var area = determinant(qh, rows, dim, out_ptr(nearzero))
    if toporient:
        area = -area
    area *= f64(qh, QH_AREAfactor)
    if tracing(qh, 4):
        fprintf(qh, 4010, cptr(ferr(qh)), cformat("qh_facetarea_simplex: area=%2.2g for point p%d, toporient %d, nearzero? %d\n"), Float64(area), Int32(pointid(qh, apex)), Int32(toporient), Int32(nearzero[0]))
    return area


def facetcenter(qh: UInt64, vertices: UInt64) raises QhullFailure -> UInt64:
    """qh_facetcenter: a temporary point, the Voronoi center of a facet's vertices."""
    var points = Array[UInt64, 1](fill=set_temp(qh, set_size(qh, vertices)))
    var vertexp = first_(vertices)
    while vertexp and load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        set_append(qh, out_ptr(points), ptr(vertex, VERTEX_point))
    var center = voronoi_center(qh, hull_dim(qh) - 1, points[0])
    set_tempfree(qh, out_ptr(points))
    return center


def findgooddist(qh: UInt64, point: UInt64, facetA: UInt64, distp: RealOut, facetlist_out: SetOut) raises QhullFailure -> UInt64:
    """qh_findgooddist: the good facet furthest above point, searching the visible facets from
    facetA (assumed visible); moves the visible facets it meets to the end of qh.facet_list."""
    var bestdist: Float64 = -REALmax
    var dist: Float64 = 0
    var bestfacet: UInt64 = 0
    var goodseen = False
    if flag(facetA, FACET_good_BIT):
        zinc_(qh, Zcheckpart)  # calls from check_bestdist occur after print stats
        bestdist = distplane_value(qh, point, facetA)
        bestfacet = facetA
        goodseen = True
    removefacet(qh, facetA)
    appendfacet(qh, facetA)
    store[UInt64](out_addr(facetlist_out), facetA)
    set_u32(facetA, FACET_visitid, next_visit_id(qh))
    var facet = load[UInt64](out_addr(facetlist_out))
    while facet and ptr(facet, FACET_next):
        var visit_id = u32(qh, QH_visit_id)
        var neighborp = first_(ptr(facet, FACET_neighbors))
        while neighborp and load[UInt64](neighborp):
            var neighbor = load[UInt64](neighborp)
            neighborp += 8
            if u32(neighbor, FACET_visitid) == visit_id:
                continue
            set_u32(neighbor, FACET_visitid, visit_id)
            if goodseen and not flag(neighbor, FACET_good_BIT):
                continue
            zinc_(qh, Zcheckpart)
            dist = distplane_value(qh, point, neighbor)
            if dist > 0:
                removefacet(qh, neighbor)
                appendfacet(qh, neighbor)
                if flag(neighbor, FACET_good_BIT):
                    goodseen = True
                    if dist > bestdist:
                        bestdist = dist
                        bestfacet = neighbor
        facet = ptr(facet, FACET_next)
    if bestfacet:
        store[Float64](out_addr(distp), bestdist)
        if tracing(qh, 2):
            fprintf(qh, 2003, cptr(ferr(qh)), cformat("qh_findgooddist: p%d is %2.2g above good facet f%d\n"), Int32(pointid(qh, point)), Float64(bestdist), Int32(facet_id(bestfacet)))
        return bestfacet
    if tracing(qh, 4):
        fprintf(qh, 4011, cptr(ferr(qh)), cformat("qh_findgooddist: no good facet for p%d above f%d\n"), Int32(pointid(qh, point)), Int32(facet_id(facetA)))
    return 0


def furthestnewvertex(qh: UInt64, unvisited: UInt32, facet: UInt64, maxdistp: RealOut) raises QhullFailure -> UInt64:
    """qh_furthestnewvertex: the furthest unvisited new vertex (qh.newvertex_list) above facet."""
    var maxvertex: UInt64 = 0
    var dist: Float64 = 0
    var maxdist = 0.0
    var vertex = ptr(qh, QH_newvertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        if flag(vertex, VERTEX_newfacet_BIT) and u32(vertex, VERTEX_visitid) <= unvisited:
            set_u32(vertex, VERTEX_visitid, u32(qh, QH_vertex_visit))
            dist = distplane_value(qh, ptr(vertex, VERTEX_point), facet)
            if dist > maxdist:
                maxdist = dist
                maxvertex = vertex
        vertex = ptr(vertex, VERTEX_next)
    if tracing(qh, 4):
        fprintf(qh, 4085, cptr(ferr(qh)), cformat("qh_furthestnewvertex: v%d dist %2.2g is furthest new vertex for f%d\n"), Int32(vgetid_(maxvertex)), Float64(maxdist), Int32(facet_id(facet)))
    store[Float64](out_addr(maxdistp), maxdist)
    return maxvertex


def furthestvertex(qh: UInt64, facetA: UInt64, facetB: UInt64, maxdistp: RealOut, mindistp: RealOut) raises QhullFailure -> UInt64:
    """qh_furthestvertex: the vertex of facetA (not in facetB) furthest above facetB, or NULL."""
    var maxvertex: UInt64 = 0
    var dist: Float64 = 0
    var maxdist = -REALmax
    var mindist = REALmax
    set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
    var vertex_visit = u32(qh, QH_vertex_visit)
    var vertexp = first_(ptr(facetB, FACET_vertices))
    while vertexp and load[UInt64](vertexp):
        set_u32(load[UInt64](vertexp), VERTEX_visitid, vertex_visit)
        vertexp += 8
    vertexp = first_(ptr(facetA, FACET_vertices))
    while vertexp and load[UInt64](vertexp):
        var vertex = load[UInt64](vertexp)
        vertexp += 8
        if u32(vertex, VERTEX_visitid) != vertex_visit:
            set_u32(vertex, VERTEX_visitid, vertex_visit)
            zinc_(qh, Zvertextests)
            dist = distplane_value(qh, ptr(vertex, VERTEX_point), facetB)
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
            fprintf(qh, 3067, cptr(ferr(qh)), cformat("qh_furthestvertex: all vertices of f%d are in f%d.  Returning 0.0 for max and mindist\n"), Int32(facet_id(facetA)), Int32(facet_id(facetB)))
        maxdist = 0.0
        mindist = 0.0
    elif tracing(qh, 4):
        fprintf(qh, 4084, cptr(ferr(qh)), cformat("qh_furthestvertex: v%d dist %2.2g is furthest (mindist %2.2g) of f%d above f%d\n"), Int32(vertex_id(maxvertex)), Float64(maxdist), Float64(mindist), Int32(facet_id(facetA)), Int32(facet_id(facetB)))
    store[Float64](out_addr(maxdistp), maxdist)
    store[Float64](out_addr(mindistp), mindist)
    return maxvertex


def getarea(qh: UInt64, facetlist: UInt64) raises QhullFailure:
    """qh_getarea: the area of each facet, and qh.totarea and qh.totvol."""
    if is_true(qh, QH_hasAreaVolume):
        return
    if i32(qh, QH_REPORTfreq) != 0:
        fprintf(qh, 8020, cptr(ferr(qh)), cformat("computing area of each facet and volume of the convex hull\n"))
    elif tracing(qh, 1):
        fprintf(qh, 1001, cptr(ferr(qh)), cformat("qh_getarea: computing area for each facet and its volume to qh.interior_point (dist*area/dim)\n"))
    set_f64(qh, QH_totvol, 0.0)
    set_f64(qh, QH_totarea, 0.0)
    var dist: Float64
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        if not ptr(facet, FACET_normal) or (flag(facet, FACET_upperdelaunay_BIT) and is_true(qh, QH_ATinfinity)):
            facet = ptr(facet, FACET_next)
            continue
        if not flag(facet, FACET_isarea_BIT):
            set_f64(facet, FACET_f, facetarea(qh, facet))
            set_flag(facet, FACET_isarea_BIT, True)
        var area = f64(facet, FACET_f)
        if is_true(qh, QH_DELAUNAY):
            if bool_u32(flag(facet, FACET_upperdelaunay_BIT)) == u32(qh, QH_UPPERdelaunay):
                set_f64(qh, QH_totarea, f64(qh, QH_totarea) + area)
        else:
            set_f64(qh, QH_totarea, f64(qh, QH_totarea) + area)
            dist = distplane_value(qh, ptr(qh, QH_interior_point), facet)
            set_f64(qh, QH_totvol, f64(qh, QH_totvol) + -dist * area / Float64(hull_dim(qh)))
        if is_true(qh, QH_PRINTstatistics):
            wadd_(qh, Wareatot, area)
            wmax_(qh, Wareamax, area)
            wmin_(qh, Wareamin, area)
        facet = ptr(facet, FACET_next)
    set_u32(qh, QH_hasAreaVolume, 1)


def gram_schmidt(qh: UInt64, dim: Int32, rows: UInt64) -> Bool:
    """qh_gram_schmidt: modified Gram-Schmidt orthogonalization of rows[dim][dim]; False if a norm is 0."""
    for i in range(Int(dim)):
        var rowi = row(rows, i)
        var norm = 0.0
        for k in range(Int(dim)):
            norm += coord(rowi, k) * coord(rowi, k)
        norm = sqrt(norm)
        wmin_(qh, Wmindenom, norm)
        if norm == 0.0:  # either 0 or overflow due to sqrt
            return False
        for k in range(Int(dim) - 1, -1, -1):
            set_coord(rowi, k, coord(rowi, k) / norm)
        for j in range(i + 1, Int(dim)):
            var rowj = row(rows, j)
            norm = 0.0
            for k in range(Int(dim)):
                norm += coord(rowi, k) * coord(rowj, k)
            for k in range(Int(dim) - 1, -1, -1):
                set_coord(rowj, k, coord(rowj, k) - coord(rowi, k) * norm)
    return True


def inthresholds(qh: UInt64, normal: UInt64, angle: RealOut) -> Bool:
    """qh_inthresholds: True if normal is within qh.lower_/upper_threshold; *angle (may be NULL)
    sums the threshold differences."""
    var within = True
    var anglep = out_addr(angle)
    if anglep:
        store[Float64](anglep, 0.0)
    var lower = ptr(qh, QH_lower_threshold)
    var upper = ptr(qh, QH_upper_threshold)
    for k in range(Int(hull_dim(qh))):
        var threshold = coord(lower, k)
        if threshold > -REALmax / 2:
            if coord(normal, k) < threshold:
                within = False
            if anglep:
                threshold -= coord(normal, k)
                store[Float64](anglep, load[Float64](anglep) + fabs_(threshold))
        if coord(upper, k) < REALmax / 2:
            threshold = coord(upper, k)
            if coord(normal, k) > threshold:
                within = False
            if anglep:
                threshold -= coord(normal, k)
                store[Float64](anglep, load[Float64](anglep) + fabs_(threshold))
    return within


def joggleinput(qh: UInt64) raises QhullFailure:
    """qh_joggleinput: joggle the input points by a random amount in [-qh.JOGGLEmax, qh.JOGGLEmax]."""
    if not ptr(qh, QH_input_points):  # first call
        set_ptr(qh, QH_input_points, ptr(qh, QH_first_point))
        set_u32(qh, QH_input_malloc, u32(qh, QH_POINTSmalloc))
        var size = i32(qh, QH_num_points) * hull_dim(qh) * 8
        set_ptr(qh, QH_first_point, qh_malloc(UInt64(Int(size))))
        if not ptr(qh, QH_first_point):
            fprintf(qh, 6009, cptr(ferr(qh)), cformat("qhull error: insufficient memory to joggle %d points\n"), Int32(i32(qh, QH_num_points)))
            errexit(qh, qh_ERRmem)
        set_u32(qh, QH_POINTSmalloc, 1)
        if f64(qh, QH_JOGGLEmax) == 0.0:
            set_f64(qh, QH_JOGGLEmax, detjoggle(qh, ptr(qh, QH_input_points), i32(qh, QH_num_points), hull_dim(qh)))
            opt_r(qh, "QJoggle", QH_JOGGLEmax)
    else:  # repeated call
        if not is_true(qh, QH_RERUN) and i32(qh, QH_build_cnt) > JOGGLEretry:
            if ((i32(qh, QH_build_cnt) - JOGGLEretry - 1) % JOGGLEagain) == 0:
                var maxjoggle = f64(qh, QH_MAXwidth) * JOGGLEmaxincrease
                if f64(qh, QH_JOGGLEmax) < maxjoggle:
                    set_f64(qh, QH_JOGGLEmax, f64(qh, QH_JOGGLEmax) * JOGGLEincrease)
                    if f64(qh, QH_JOGGLEmax) > maxjoggle:
                        set_f64(qh, QH_JOGGLEmax, maxjoggle)
        opt_r(qh, "QJoggle", QH_JOGGLEmax)
    if i32(qh, QH_build_cnt) > 1 and f64(qh, QH_JOGGLEmax) > fmax_(f64(qh, QH_MAXwidth) / 4, 0.1):
        fprintf(qh, 6010, cptr(ferr(qh)), cformat("qhull input error (qh_joggleinput): the current joggle for 'QJn', %.2g, is too large for the width\nof the input.  If possible, recompile Qhull with higher-precision reals.\n"), Float64(f64(qh, QH_JOGGLEmax)))
        errexit(qh, qh_ERRinput)
    # for some reason, using qh->ROTATErandom and qh_RANDOMseed does not repeat the run. Use 'TRn' instead
    var seed = Array[Int32, 1](fill=rand(qh))
    option(qh, cstr("_joggle-seed"), out_ptr(seed), out_at[Float64](0))
    if tracing(qh, 0):
        fprintf(qh, 6, cptr(ferr(qh)), cformat("qh_joggleinput: joggle input by %4.4g with seed %d\n"), Float64(f64(qh, QH_JOGGLEmax)), Int32(seed[0]))
    var inputp = ptr(qh, QH_input_points)
    var coordp = ptr(qh, QH_first_point)
    var randa = 2.0 * f64(qh, QH_JOGGLEmax) / RANDOM_MAX
    var randb = -f64(qh, QH_JOGGLEmax)
    var size = Int(i32(qh, QH_num_points) * hull_dim(qh))
    for i in range(size):
        var randr = random_int(qh)
        set_coord(coordp, i, coord(inputp, i) + (randr * randa + randb))
    if is_true(qh, QH_DELAUNAY):
        set_f64(qh, QH_last_newhigh, REALmax)
        set_f64(qh, QH_last_high, REALmax)
        set_f64(qh, QH_last_low, REALmax)
        setdelaunay(qh, hull_dim(qh), i32(qh, QH_num_points), ptr(qh, QH_first_point))


def maxabsval(normal: UInt64, dim: Int32) -> UInt64:
    """qh_maxabsval: the address of the coordinate with the largest absolute value."""
    var maxval = -REALmax
    var maxp: UInt64 = 0
    for k in range(Int(dim)):
        var absval = fabs_(coord(normal, k))
        if absval > maxval:
            maxval = absval
            maxp = normal + UInt64(k * 8)
    return maxp


def maxmin(qh: UInt64, points: UInt64, numpoints: Int32, dimension: Int32) raises QhullFailure -> UInt64:
    """qh_maxmin: a temporary set of the min and max points for each dimension; sets qh.MAXabs_coord,
    qh.MAXsumcoord, qh.MAXwidth and qh.NEARzero."""
    set_f64(qh, QH_max_outside, 0.0)
    set_f64(qh, QH_MAXabs_coord, 0.0)
    set_f64(qh, QH_MAXwidth, -REALmax)
    set_f64(qh, QH_MAXsumcoord, 0.0)
    set_f64(qh, QH_min_vertex, 0.0)
    set_u32(qh, QH_WAScoplanar, 0)
    if is_true(qh, QH_ZEROcentrum):
        set_u32(qh, QH_ZEROall_ok, 1)
    # the consistency check of REALmin, REALepsilon and REALmax (QH6011) holds for these constants
    var set = Array[UInt64, 1](fill=set_temp(qh, 2 * dimension))
    if tracing(qh, 1):
        fprintf(qh, 8082, cptr(ferr(qh)), cformat("qh_maxmin: dim             min             max           width    nearzero  min-point  max-point\n"))
    var goodpointp = ptr(qh, QH_GOODpointp)
    for k in range(Int(dimension)):
        var minimum: UInt64
        var maximum: UInt64
        if points == goodpointp:
            minimum = points + UInt64(Int(dimension) * 8)
            maximum = minimum
        else:
            minimum = points
            maximum = points
        var point = points
        var pointtemp = points_end(qh, points, numpoints)
        while point < pointtemp:
            if point != goodpointp:
                if coord(maximum, k) < coord(point, k):
                    maximum = point
                elif coord(minimum, k) > coord(point, k):
                    minimum = point
            point = next_point(qh, point)
        if k == Int(dimension) - 1:
            set_f64(qh, QH_MINlastcoord, coord(minimum, k))
            set_f64(qh, QH_MAXlastcoord, coord(maximum, k))
        var maxcoord: Float64
        if is_true(qh, QH_SCALElast) and k == Int(dimension) - 1:
            maxcoord = f64(qh, QH_MAXabs_coord)
        else:
            maxcoord = fmax_(coord(maximum, k), -coord(minimum, k))
            if goodpointp:
                var goodcoord = fmax_(coord(goodpointp, k), -coord(goodpointp, k))
                if maxcoord < goodcoord:
                    maxcoord = goodcoord
            var temp = coord(maximum, k) - coord(minimum, k)
            if f64(qh, QH_MAXwidth) < temp:
                set_f64(qh, QH_MAXwidth, temp)
        if f64(qh, QH_MAXabs_coord) < maxcoord:
            set_f64(qh, QH_MAXabs_coord, maxcoord)
        set_f64(qh, QH_MAXsumcoord, f64(qh, QH_MAXsumcoord) + maxcoord)
        set_append(qh, out_ptr(set), minimum)
        set_append(qh, out_ptr(set), maximum)
        # calculation of qh NEARzero is based on Golub & van Loan, 1983, Eq. 4.4-13 for "Gaussian
        # elimination with complete pivoting".  Golub & van Loan say that n^3 can be ignored and 10
        # be used in place of rho
        set_coord(ptr(qh, QH_NEARzero), k, 80 * f64(qh, QH_MAXsumcoord) * REALepsilon)
        if tracing(qh, 1):
            fprintf(qh, 8106, cptr(ferr(qh)), cformat("           %3d % 14.8e % 14.8e % 14.8e  %4.4e  p%-9d p%-d\n"), Int32(k), Float64(coord(minimum, k)), Float64(coord(maximum, k)), Float64(coord(maximum, k) - coord(minimum, k)), Float64(coord(ptr(qh, QH_NEARzero), k)), Int32(pointid(qh, minimum)), Int32(pointid(qh, maximum)))
        if is_true(qh, QH_SCALElast) and k == Int(dimension) - 1 and tracing(qh, 1):
            fprintf(qh, 8107, cptr(ferr(qh)), cformat("           last coordinate scaled to (%4.4g, %4.4g), width %4.4e for option 'Qbb'\n"), Float64(f64(qh, QH_MAXabs_coord) - f64(qh, QH_MAXwidth)), Float64(f64(qh, QH_MAXabs_coord)), Float64(f64(qh, QH_MAXwidth)))
    if i32(qh, QH_IStracing) >= 1:
        printpoints(qh, ferr(qh), cstr("qh_maxmin: found the max and min points (by dim):"), set[0])
    return set[0]


def maxouter(qh: UInt64) raises QhullFailure -> Float64:
    """qh_maxouter: the maximum distance from a facet to its outer plane (includes qh.DISTround)."""
    var dist = fmax_(f64(qh, QH_max_outside), f64(qh, QH_DISTround))
    dist += f64(qh, QH_DISTround)
    if tracing(qh, 4):
        fprintf(qh, 4012, cptr(ferr(qh)), cformat("qh_maxouter: max distance from facet to outer plane is %4.4g, qh.max_outside is %4.4g\n"), Float64(dist), Float64(f64(qh, QH_max_outside)))
    return dist


def maxsimplex(qh: UInt64, dim: Int32, maxpoints: UInt64, points: UInt64, numpoints: Int32, simplex: SetOut) raises QhullFailure:
    """qh_maxsimplex: extend *simplex to dim+1 points of maximum determinant, from maxpoints first and
    then from all points."""
    var simplexp = out_addr(simplex)
    var nearzero = Array[UInt32, 1](fill=0)
    var maxnearzero: UInt32 = 0
    var minx: UInt64 = 0
    var maxx: UInt64 = 0
    var maxdet: Float64
    var prevdet = -1.0
    var mincoord = REALmax
    var maxcoord = -REALmax
    var goodpointp = ptr(qh, QH_GOODpointp)
    if f64(qh, QH_MAXwidth) <= 0.0:
        fprintf(qh, 6421, cptr(ferr(qh)), cformat("qhull internal error (qh_maxsimplex): qh.MAXwidth required for qh_maxsimplex.  Used to estimate determinate\n"))
        errexit(qh, qh_ERRqhull)
    var sizinit = set_size(qh, load[UInt64](simplexp))
    if sizinit >= 2:
        maxdet = external_call["pow", Float64](f64(qh, QH_MAXwidth), Float64(sizinit - 1))
    else:
        if set_size(qh, maxpoints) >= 2:
            var pointp = first_(maxpoints)
            while pointp and load[UInt64](pointp):
                var point = load[UInt64](pointp)
                pointp += 8
                if maxcoord < coord(point, 0):
                    maxcoord = coord(point, 0)
                    maxx = point
                if mincoord > coord(point, 0):
                    mincoord = coord(point, 0)
                    minx = point
        else:
            var point = points
            var pointtemp = points_end(qh, points, numpoints)
            while point < pointtemp:
                if point != goodpointp:
                    if maxcoord < coord(point, 0):
                        maxcoord = coord(point, 0)
                        maxx = point
                    if mincoord > coord(point, 0):
                        mincoord = coord(point, 0)
                        minx = point
                point = next_point(qh, point)
        maxdet = maxcoord - mincoord
        _ = set_unique(qh, simplex, minx)
        if set_size(qh, load[UInt64](simplexp)) < 2:
            _ = set_unique(qh, simplex, maxx)
        sizinit = set_size(qh, load[UInt64](simplexp))
        if sizinit < 2:
            joggle_restart(qh, "input has same x coordinate")
            if zval_(qh, Zsetplane) > hull_dim(qh) + 1:
                fprintf(qh, 6012, cptr(ferr(qh)), cformat("qhull precision error (qh_maxsimplex for voronoi_center): %d points with the same x coordinate %4.4g\n"), Int32(set_size(qh, maxpoints) + numpoints), Float64(mincoord))
                errexit(qh, qh_ERRprec)
            else:
                fprintf(qh, 6013, cptr(ferr(qh)), cformat("qhull input error: input is less than %d-dimensional since all points have the same x coordinate %4.4g\n"), Int32(hull_dim(qh)), Float64(mincoord))
                errexit(qh, qh_ERRinput)
    for ii in range(Int(sizinit), Int(dim) + 1):
        var i = Int32(ii)
        prevdet = maxdet
        var maxpoint: UInt64 = 0
        maxdet = -1.0
        var pointp = first_(maxpoints)
        while pointp and load[UInt64](pointp):
            var point = load[UInt64](pointp)
            pointp += 8
            if set_in(load[UInt64](simplexp), point) == 0 and point != maxpoint:
                # retests maxpoints if duplicate or multiple iterations
                var det = fabs_(detsimplex(qh, point, load[UInt64](simplexp), i, out_ptr(nearzero)))
                if det > maxdet:
                    maxdet = det
                    maxpoint = point
                    maxnearzero = nearzero[0]
        var maybe_falsenarrow = False
        var ratio = 1.0
        var targetdet = prevdet * f64(qh, QH_MAXwidth)
        var mindet = 10 * RATIOmaxsimplex * targetdet
        if maxdet > 0.0:
            ratio = guarded_div(maxdet, targetdet)
            if ratio < RATIOmaxsimplex:
                maybe_falsenarrow = True
        if not maxpoint or maxnearzero or maybe_falsenarrow:
            zinc_(qh, Zsearchpoints)
            if not maxpoint:
                if tracing(qh, 0):
                    fprintf(qh, 7, cptr(ferr(qh)), cformat("qh_maxsimplex: searching all points for %d-th initial vertex, better than mindet %4.4g, targetdet %4.4g\n"), Int32(i + 1), Float64(mindet), Float64(targetdet))
            elif is_true(qh, QH_ALLpoints):
                if tracing(qh, 0):
                    fprintf(qh, 30, cptr(ferr(qh)), cformat("qh_maxsimplex: searching all points ('Qs') for %d-th initial vertex, better than p%d det %4.4g, targetdet %4.4g, ratio %4.4g\n"), Int32(i + 1), Int32(pointid(qh, maxpoint)), Float64(maxdet), Float64(targetdet), Float64(ratio))
            elif maybe_falsenarrow:
                if tracing(qh, 0):
                    fprintf(qh, 17, cptr(ferr(qh)), cformat("qh_maxsimplex: searching all points for %d-th initial vertex, better than p%d det %4.4g and mindet %4.4g, ratio %4.4g\n"), Int32(i + 1), Int32(pointid(qh, maxpoint)), Float64(maxdet), Float64(mindet), Float64(ratio))
            elif tracing(qh, 0):
                fprintf(qh, 8, cptr(ferr(qh)), cformat("qh_maxsimplex: searching all points for %d-th initial vertex, better than p%d det %2.2g and mindet %4.4g, targetdet %4.4g\n"), Int32(i + 1), Int32(pointid(qh, maxpoint)), Float64(maxdet), Float64(mindet), Float64(targetdet))
            var point = points
            var pointtemp = points_end(qh, points, numpoints)
            while point < pointtemp:
                if point != goodpointp and set_in(maxpoints, point) == 0 \
                        and set_in(load[UInt64](simplexp), point) == 0:
                    var det = fabs_(detsimplex(qh, point, load[UInt64](simplexp), i, out_ptr(nearzero)))
                    if det > maxdet:
                        maxdet = det
                        maxpoint = point
                        maxnearzero = nearzero[0]
                        if not maxnearzero and not is_true(qh, QH_ALLpoints) and maxdet > mindet:
                            break
                point = next_point(qh, point)
        if not maxpoint:
            fprintf(qh, 6014, cptr(ferr(qh)), cformat("qhull internal error (qh_maxsimplex): not enough points available\n"))
            errexit(qh, qh_ERRqhull)
        set_append(qh, simplex, maxpoint)
        if tracing(qh, 1):
            fprintf(qh, 1002, cptr(ferr(qh)), cformat("qh_maxsimplex: selected point p%d for %d`th initial vertex, det=%4.4g, targetdet=%4.4g, mindet=%4.4g\n"), Int32(pointid(qh, maxpoint)), Int32(i + 1), Float64(maxdet), Float64(prevdet * f64(qh, QH_MAXwidth)), Float64(mindet))


def minabsval(normal: UInt64, dim: Int32) -> Float64:
    """qh_minabsval: the maximum absolute value of the coordinates (named as in qhull)."""
    var minval = 0.0
    var maxval = 0.0
    for k in range(Int(dim)):
        if maxval < coord(normal, k):
            maxval = coord(normal, k)
        if minval > coord(normal, k):
            minval = coord(normal, k)
    return fmax_(maxval, -minval)


def mindiff(vec_a: UInt64, vec_b: UInt64, dim: Int32) -> Int32:
    """qh_mindiff: the index of the smallest coordinate difference."""
    var mindiff = REALmax
    var mink: Int32 = 0
    for k in range(Int(dim)):
        var diff = coord(vec_a, k) - coord(vec_b, k)
        diff = fabs_(diff)
        if diff < mindiff:
            mindiff = diff
            mink = Int32(k)
    return mink


def orientoutside(qh: UInt64, facet: UInt64) raises QhullFailure -> UInt32:
    """qh_orientoutside: flip the facet's hyperplane if qh.interior_point is above it."""
    var dist: Float64
    dist = distplane_value(qh, ptr(qh, QH_interior_point), facet)
    if dist > 0:
        var normal = ptr(facet, FACET_normal)
        for k in range(Int(hull_dim(qh)) - 1, -1, -1):
            set_coord(normal, k, -coord(normal, k))
        set_f64(facet, FACET_offset, -f64(facet, FACET_offset))
        return 1
    return 0


def outerinner(qh: UInt64, facet: UInt64, outerplane_out: RealOut, innerplane_out: RealOut) raises QhullFailure:
    """qh_outerinner: the outer and inner planes of facet (or of all facets if NULL); either out
    pointer may be NULL."""
    var outerplane = out_addr(outerplane_out)
    var innerplane = out_addr(innerplane_out)
    if outerplane:
        if not facet or not is_true(qh, QH_maxoutdone):  # qh_MAXoutside is defined
            store[Float64](outerplane, maxouter(qh))  # includes qh.DISTround
        else:
            store[Float64](outerplane, f64(facet, FACET_maxoutside) + f64(qh, QH_DISTround))
        if f64(qh, QH_JOGGLEmax) < REALmax / 2:
            store[Float64](outerplane, load[Float64](outerplane)
                           + f64(qh, QH_JOGGLEmax) * sqrt(Float64(hull_dim(qh))))
    if innerplane:
        if facet:
            var dist: Float64
            var mindist = REALmax
            var vertexp = first_(ptr(facet, FACET_vertices))
            while vertexp and load[UInt64](vertexp):
                var vertex = load[UInt64](vertexp)
                vertexp += 8
                zinc_(qh, Zdistio)
                dist = distplane_value(qh, ptr(vertex, VERTEX_point), facet)
                if mindist > dist:
                    mindist = dist
            store[Float64](innerplane, mindist - f64(qh, QH_DISTround))
        else:
            store[Float64](innerplane, f64(qh, QH_min_vertex) - f64(qh, QH_DISTround))
        if f64(qh, QH_JOGGLEmax) < REALmax / 2:
            store[Float64](innerplane, load[Float64](innerplane)
                           - f64(qh, QH_JOGGLEmax) * sqrt(Float64(hull_dim(qh))))


def pointdist(point1: UInt64, point2: UInt64, dim: Int32) -> Float64:
    """qh_pointdist: the distance between two points, or its square if dim < 0."""
    var dist = 0.0
    var n = Int(dim) if dim > 0 else Int(-dim)
    for k in range(n):
        var diff = coord(point1, k) - coord(point2, k)
        dist += diff * diff
    if dim > 0:
        return sqrt(dist)
    return dist


def printmatrix(qh: UInt64, fp: UInt64, string: UInt64, rows: UInt64, numrow: Int32, numcol: Int32) raises QhullFailure:
    """qh_printmatrix: print a matrix with a title line."""
    fprintf(qh, 9001, cptr(fp), cformat("%s\n"), cptr(string))
    for i in range(Int(numrow)):
        var rowp = row(rows, i)
        for k in range(Int(numcol)):
            fprintf(qh, 9002, cptr(fp), cformat("%6.3g "), Float64(coord(rowp, k)))
        fprintf(qh, 9003, cptr(fp), cformat("\n"))


def printpoints(qh: UInt64, fp: UInt64, string: UInt64, points: UInt64) raises QhullFailure:
    """qh_printpoints: print the point ids of a set, after an optional title."""
    if string:
        fprintf(qh, 9004, cptr(fp), cformat("%s"), cptr(string))
        var pointp = first_(points)
        while pointp and load[UInt64](pointp):
            fprintf(qh, 9005, cptr(fp), cformat(" p%d"), Int32(pointid(qh, load[UInt64](pointp))))
            pointp += 8
        fprintf(qh, 9006, cptr(fp), cformat("\n"))
    else:
        var pointp = first_(points)
        while pointp and load[UInt64](pointp):
            fprintf(qh, 9007, cptr(fp), cformat(" %d"), Int32(pointid(qh, load[UInt64](pointp))))
            pointp += 8
        fprintf(qh, 9008, cptr(fp), cformat("\n"))


def projectinput(qh: UInt64) raises QhullFailure:
    """qh_projectinput: drop the input dimensions with lower and upper bound 0 ('Qbk:0Bk:0'), add the
    Delaunay paraboloid coordinate, and the point at infinity for 'Qz'."""
    var input_dim = i32(qh, QH_input_dim)
    var newdim = input_dim
    var newnum = i32(qh, QH_num_points)
    var projectsize = input_dim + 1
    var project = mem_alloc(qh, projectsize)
    _ = external_call["memset", UInt64](project, Int32(0), UInt64(Int(projectsize)))
    var lower_bound = ptr(qh, QH_lower_bound)
    var upper_bound = ptr(qh, QH_upper_bound)
    var k = 0
    while k < Int(input_dim):  # skip Delaunay bound
        if coord(lower_bound, k) == 0.0 and coord(upper_bound, k) == 0.0:
            store[Int8](project + UInt64(k), -1)
            newdim -= 1
        k += 1
    if is_true(qh, QH_DELAUNAY):
        store[Int8](project + UInt64(k), 1)
        newdim += 1
        if is_true(qh, QH_ATinfinity):
            newnum += 1
    if newdim != hull_dim(qh):
        mem_free(qh, project, projectsize)
        fprintf(qh, 6015, cptr(ferr(qh)), cformat("qhull internal error (qh_projectinput): dimension after projection %d != hull_dim %d\n"), Int32(newdim), Int32(hull_dim(qh)))
        errexit(qh, qh_ERRqhull)
    var newpoints = qh_malloc(UInt64(Int(newnum * newdim) * 8))
    set_ptr(qh, QH_temp_malloc, newpoints)
    if not newpoints:
        mem_free(qh, project, projectsize)
        fprintf(qh, 6016, cptr(ferr(qh)), cformat("qhull error: insufficient memory to project %d points\n"), Int32(i32(qh, QH_num_points)))
        errexit(qh, qh_ERRmem)
    # qh_projectpoints throws error if mismatched dimensions
    projectpoints(qh, project, input_dim + 1, ptr(qh, QH_first_point), i32(qh, QH_num_points), input_dim,
                  newpoints, newdim)
    if tracing(qh, 1):
        fprintf(qh, 1003, cptr(ferr(qh)), cformat("qh_projectinput: updating lower and upper_bound\n"))
    projectpoints(qh, project, input_dim + 1, lower_bound, 1, input_dim + 1, lower_bound, newdim + 1)
    projectpoints(qh, project, input_dim + 1, upper_bound, 1, input_dim + 1, upper_bound, newdim + 1)
    if is_true(qh, QH_HALFspace):
        if not ptr(qh, QH_feasible_point):
            mem_free(qh, project, projectsize)
            fprintf(qh, 6017, cptr(ferr(qh)), cformat("qhull internal error (qh_projectinput): HALFspace defined without qh.feasible_point\n"))
            errexit(qh, qh_ERRqhull)
        projectpoints(qh, project, input_dim, ptr(qh, QH_feasible_point), 1, input_dim,
                      ptr(qh, QH_feasible_point), newdim)
    mem_free(qh, project, projectsize)
    if is_true(qh, QH_POINTSmalloc):
        qh_free(ptr(qh, QH_first_point))
    set_ptr(qh, QH_first_point, newpoints)
    set_u32(qh, QH_POINTSmalloc, 1)
    set_ptr(qh, QH_temp_malloc, 0)
    if is_true(qh, QH_DELAUNAY) and is_true(qh, QH_ATinfinity):
        var hd = Int(hull_dim(qh))
        var num_points = Int(i32(qh, QH_num_points))
        var coordp = ptr(qh, QH_first_point)
        var infinity = coordp + UInt64(hd * num_points * 8)
        var maxboloid = 0.0
        for j in range(hd - 1):
            set_coord(infinity, j, 0.0)
        for _ in range(num_points):
            var paraboloid = 0.0
            for j in range(hd - 1):
                paraboloid += coord(coordp, 0) * coord(coordp, 0)
                set_coord(infinity, j, coord(infinity, j) + coord(coordp, 0))
                coordp += 8
            store[Float64](coordp, paraboloid)
            coordp += 8
            if maxboloid < paraboloid:
                maxboloid = paraboloid
        # coordp == infinity
        for _ in range(hd - 1):
            store[Float64](coordp, load[Float64](coordp) / Float64(num_points))
            coordp += 8
        store[Float64](coordp, maxboloid * 1.1)
        set_i32(qh, QH_num_points, i32(qh, QH_num_points) + 1)
        if tracing(qh, 0):
            fprintf(qh, 9, cptr(ferr(qh)), cformat("qh_projectinput: projected points to paraboloid for Delaunay\n"))
    elif is_true(qh, QH_DELAUNAY):  # !qh->ATinfinity
        setdelaunay(qh, hull_dim(qh), i32(qh, QH_num_points), ptr(qh, QH_first_point))


def projectpoints(qh: UInt64, project: UInt64, n: Int32, points: UInt64, numpoints: Int32, dim: Int32,
                  newpoints: UInt64, newdim: Int32) raises QhullFailure:
    """qh_projectpoints: project points of dim to newpoints of newdim by project[n] (-1 delete,
    0 keep, 1 add a 0 coordinate)."""
    var testdim = dim
    var oldk: Int32 = 0
    var newk: Int32 = 0
    for k in range(Int(n)):
        testdim += Int32(load[Int8](project + UInt64(k)))
    if testdim != newdim:
        fprintf(qh, 6018, cptr(ferr(qh)), cformat("qhull internal error (qh_projectpoints): newdim %d should be %d after projection\n"), Int32(newdim), Int32(testdim))
        errexit(qh, qh_ERRqhull)
    for j in range(Int(n)):
        var pj = load[Int8](project + UInt64(j))
        if pj == -1:
            oldk += 1
        else:
            var newp = newpoints + UInt64(Int(newk) * 8)
            newk += 1
            var oldp: UInt64
            if pj == 1:
                if oldk >= dim:
                    continue
                oldp = points + UInt64(Int(oldk) * 8)
            else:
                oldp = points + UInt64(Int(oldk) * 8)
                oldk += 1
            for _ in range(Int(numpoints)):
                store[Float64](newp, load[Float64](oldp))
                newp += UInt64(Int(newdim) * 8)
                oldp += UInt64(Int(dim) * 8)
        if oldk >= dim:
            break
    if tracing(qh, 1):
        fprintf(qh, 1004, cptr(ferr(qh)), cformat("qh_projectpoints: projected %d points from dim %d to dim %d\n"), Int32(numpoints), Int32(dim), Int32(newdim))


def rotateinput(qh: UInt64, rows: UInt64) raises QhullFailure:
    """qh_rotateinput: rotate the input points by rows (copying them first if not qh_malloc'd)."""
    if not is_true(qh, QH_POINTSmalloc):
        set_ptr(qh, QH_first_point, copypoints(qh, ptr(qh, QH_first_point), i32(qh, QH_num_points), hull_dim(qh)))
        set_u32(qh, QH_POINTSmalloc, 1)
    rotatepoints(qh, ptr(qh, QH_first_point), i32(qh, QH_num_points), hull_dim(qh), rows)


def rotatepoints(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, rows: UInt64) raises QhullFailure:
    """qh_rotatepoints: rotate the points by rows[dim][dim] (rows[dim] is scratch)."""
    if i32(qh, QH_IStracing) >= 1:
        printmatrix(qh, ferr(qh), cstr("qh_rotatepoints: rotate points by"), rows, dim, dim)
    var point = points
    for _ in range(Int(numpoints)):
        var newval = row(rows, Int(dim))
        for i in range(Int(dim)):
            var rowi = row(rows, i)
            var sum = 0.0
            for k in range(Int(dim)):
                sum += coord(rowi, k) * coord(point, k)
            set_coord(newval, i, sum)
        for k in range(Int(dim) - 1, -1, -1):
            set_coord(point, k, coord(newval, k))
        point += UInt64(Int(dim) * 8)


def scaleinput(qh: UInt64) raises QhullFailure:
    """qh_scaleinput: scale the input points to qh.lower_bound and qh.upper_bound."""
    if not is_true(qh, QH_POINTSmalloc):
        set_ptr(qh, QH_first_point, copypoints(qh, ptr(qh, QH_first_point), i32(qh, QH_num_points), hull_dim(qh)))
        set_u32(qh, QH_POINTSmalloc, 1)
    scalepoints(qh, ptr(qh, QH_first_point), i32(qh, QH_num_points), hull_dim(qh), ptr(qh, QH_lower_bound),
                ptr(qh, QH_upper_bound))


def scalelast(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, low: Float64, high: Float64,
              newhigh: Float64) raises QhullFailure:
    """qh_scalelast: scale the last coordinate from [low, high] to [0, newhigh]."""
    var nearzero = Array[UInt32, 1](fill=0)
    var newlow = 0.0
    if tracing(qh, 4):
        fprintf(qh, 4013, cptr(ferr(qh)), cformat("qh_scalelast: scale last coordinate from [%2.2g, %2.2g] to [%2.2g, %2.2g]\n"), Float64(low), Float64(high), Float64(newlow), Float64(newhigh))
    set_f64(qh, QH_last_low, low)
    set_f64(qh, QH_last_high, high)
    set_f64(qh, QH_last_newhigh, newhigh)
    var scale = divzero(newhigh - newlow, high - low, f64(qh, QH_MINdenom_1), out_ptr(nearzero))
    if nearzero[0]:
        if is_true(qh, QH_DELAUNAY):
            fprintf(qh, 6019, cptr(ferr(qh)), cformat("qhull input error (qh_scalelast): can not scale last coordinate to [%4.4g, %4.4g].  Input is cocircular or cospherical.   Use option 'Qz' to add a point at infinity.\n"), Float64(newlow), Float64(newhigh))
        else:
            fprintf(qh, 6020, cptr(ferr(qh)), cformat("qhull input error (qh_scalelast): can not scale last coordinate to [%4.4g, %4.4g].  New bounds are too wide for compared to existing bounds [%4.4g, %4.4g] (width %4.4g)\n"), Float64(newlow), Float64(newhigh), Float64(low), Float64(high), Float64(high - low))
        errexit(qh, qh_ERRinput)
    var shift = newlow - low * scale
    var coordp = points + UInt64(Int(dim - 1) * 8)
    for _ in range(Int(numpoints)):
        store[Float64](coordp, load[Float64](coordp) * scale + shift)
        coordp += UInt64(Int(dim) * 8)


def scalepoints(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, newlows: UInt64, newhighs: UInt64) raises QhullFailure:
    """qh_scalepoints: scale each coordinate to [newlows[k], newhighs[k]] (REALmax bounds are skipped)."""
    var nearzero = Array[UInt32, 1](fill=0)
    var stride = UInt64(Int(dim) * 8)
    for k in range(Int(dim)):
        var newhigh = coord(newhighs, k)
        var newlow = coord(newlows, k)
        if newhigh > REALmax / 2 and newlow < -REALmax / 2:
            continue
        var low = REALmax
        var high = -REALmax
        var coordp = points + UInt64(k * 8)
        for _ in range(Int(numpoints)):
            var c = load[Float64](coordp)
            if low > c:
                low = c
            if high < c:
                high = c
            coordp += stride
        if newhigh > REALmax / 2:
            newhigh = high
        if newlow < -REALmax / 2:
            newlow = low
        if is_true(qh, QH_DELAUNAY) and k == Int(dim) - 1 and newhigh < newlow:
            fprintf(qh, 6021, cptr(ferr(qh)), cformat("qhull input error: 'Qb%d' or 'QB%d' inverts paraboloid since high bound %.2g < low bound %.2g\n"), Int32(k), Int32(k), Float64(newhigh), Float64(newlow))
            errexit(qh, qh_ERRinput)
        var scale = divzero(newhigh - newlow, high - low, f64(qh, QH_MINdenom_1), out_ptr(nearzero))
        if nearzero[0]:
            fprintf(qh, 6022, cptr(ferr(qh)), cformat("qhull input error: %d'th dimension's new bounds [%2.2g, %2.2g] too wide for\nexisting bounds [%2.2g, %2.2g]\n"), Int32(k), Float64(newlow), Float64(newhigh), Float64(low), Float64(high))
            errexit(qh, qh_ERRinput)
        var shift = (newlow * high - low * newhigh) / (high - low)
        coordp = points + UInt64(k * 8)
        for _ in range(Int(numpoints)):
            store[Float64](coordp, load[Float64](coordp) * scale + shift)
            coordp += stride
        var mincoord: Float64
        var maxcoord: Float64
        if newlow < newhigh:
            mincoord = newlow
            maxcoord = newhigh
        else:
            mincoord = newhigh
            maxcoord = newlow
        coordp = points + UInt64(k * 8)
        for _ in range(Int(numpoints)):
            if load[Float64](coordp) > maxcoord:  # because of roundoff error
                store[Float64](coordp, maxcoord)
            if load[Float64](coordp) < mincoord:
                store[Float64](coordp, mincoord)
            coordp += stride
        if tracing(qh, 0):
            fprintf(qh, 10, cptr(ferr(qh)), cformat("qh_scalepoints: scaled %d'th coordinate [%2.2g, %2.2g] to [%.2g, %.2g] for %d points by %2.2g and shifted %2.2g\n"), Int32(k), Float64(low), Float64(high), Float64(newlow), Float64(newhigh), Int32(numpoints), Float64(scale), Float64(shift))


def setdelaunay(qh: UInt64, dim: Int32, count: Int32, points: UInt64) raises QhullFailure:
    """qh_setdelaunay: set the last coordinate of each point to the sum of squares of the others."""
    if tracing(qh, 0):
        fprintf(qh, 11, cptr(ferr(qh)), cformat("qh_setdelaunay: project %d points to paraboloid for Delaunay triangulation\n"), Int32(count))
    var coordp = points
    for _ in range(Int(count)):
        var c = load[Float64](coordp)
        coordp += 8
        var paraboloid = c * c
        for _ in range(Int(dim) - 2):
            c = load[Float64](coordp)
            coordp += 8
            paraboloid += c * c
        store[Float64](coordp, paraboloid)
        coordp += 8
    if f64(qh, QH_last_low) < REALmax / 2:
        scalelast(qh, points, count, dim, f64(qh, QH_last_low), f64(qh, QH_last_high), f64(qh, QH_last_newhigh))


def sethalfspace(qh: UInt64, dim: Int32, coords: UInt64, nextp: SetOut, normal: UInt64, offset: UInt64,
                 feasible: UInt64) raises QhullFailure -> UInt32:
    """qh_sethalfspace: the dual point of the halfspace [normal, *offset] about feasible; False if
    feasible is not clearly inside."""
    var dist = load[Float64](offset)
    var ok = True
    for k in range(Int(dim)):
        dist += coord(normal, k) * coord(feasible, k)
    if dist > 0:
        ok = False
    elif dist < -f64(qh, QH_MINdenom):
        for k in range(Int(dim)):
            set_coord(coords, k, coord(normal, k) / -dist)
    else:
        var zerodiv = Array[UInt32, 1](fill=0)
        for k in range(Int(dim)):
            set_coord(coords, k, divzero(coord(normal, k), -dist, f64(qh, QH_MINdenom_1), out_ptr(zerodiv)))
            if zerodiv[0]:
                ok = False
                break
    if ok:
        store[UInt64](out_addr(nextp), coords + UInt64(Int(dim) * 8))
        if i32(qh, QH_IStracing) >= 4:
            fprintf(qh, 8021, cptr(ferr(qh)), cformat("qh_sethalfspace: halfspace at offset %6.2g to point: "), Float64(load[Float64](offset)))
            for k in range(Int(dim)):
                fprintf(qh, 8022, cptr(ferr(qh)), cformat(" %6.2g"), Float64(coord(coords, k)))
            fprintf(qh, 8023, cptr(ferr(qh)), cformat("\n"))
        return 1
    # LABELerroroutside
    fprintf(qh, 6023, cptr(ferr(qh)), cformat("qhull input error: feasible point is not clearly inside halfspace\nfeasible point: "))
    for k in range(Int(dim)):
        fprintf(qh, 8024, cptr(ferr(qh)), cformat(REAL_1), Float64(coord(feasible, k)))
    fprintf(qh, 8025, cptr(ferr(qh)), cformat("\n     halfspace: "))
    for k in range(Int(dim)):
        fprintf(qh, 8026, cptr(ferr(qh)), cformat(REAL_1), Float64(coord(normal, k)))
    fprintf(qh, 8027, cptr(ferr(qh)), cformat("\n     at offset: "))
    fprintf(qh, 8028, cptr(ferr(qh)), cformat(REAL_1), Float64(load[Float64](offset)))
    fprintf(qh, 8029, cptr(ferr(qh)), cformat(" and distance: "))
    fprintf(qh, 8030, cptr(ferr(qh)), cformat(REAL_1), Float64(dist))
    fprintf(qh, 8031, cptr(ferr(qh)), cformat("\n"))
    return 0


def sethalfspace_all(qh: UInt64, dim: Int32, count: Int32, halfspaces: UInt64, feasible: UInt64) raises QhullFailure -> UInt64:
    """qh_sethalfspace_all: the qh_malloc'd dual points of count halfspaces about feasible."""
    if tracing(qh, 0):
        fprintf(qh, 12, cptr(ferr(qh)), cformat("qh_sethalfspace_all: compute dual for halfspace intersection\n"))
    var newdim = dim - 1
    var newpoints = qh_malloc(UInt64(Int(count * newdim) * 8))
    if not newpoints:
        fprintf(qh, 6024, cptr(ferr(qh)), cformat("qhull error: insufficient memory to compute dual of %d halfspaces\n"), Int32(count))
        errexit(qh, qh_ERRmem)
    var coordp = Array[UInt64, 1](fill=newpoints)
    var normalp = halfspaces
    for i in range(Int(count)):
        var offsetp = normalp + UInt64(Int(newdim) * 8)
        if not sethalfspace(qh, newdim, coordp[0], out_ptr(coordp), normalp, offsetp, feasible):
            qh_free(newpoints)  # feasible is not inside halfspace as reported by qh_sethalfspace
            fprintf(qh, 8032, cptr(ferr(qh)), cformat("The halfspace was at index %d\n"), Int32(i))
            errexit(qh, qh_ERRinput)
        normalp = offsetp + 8
    return newpoints


def sharpnewfacets(qh: UInt64) raises QhullFailure -> UInt32:
    """qh_sharpnewfacets: True if the new facets' normals lie in different quadrants."""
    var issharp = False
    var hd = Int(hull_dim(qh))
    var quadrant = mem_alloc(qh, Int32(hd * 4))
    var newfacet_list = ptr(qh, QH_newfacet_list)
    var facet = newfacet_list
    while facet and ptr(facet, FACET_next):
        var normal = ptr(facet, FACET_normal)
        if facet == newfacet_list:
            for k in range(hd - 1, -1, -1):
                store[Int32](quadrant + UInt64(k * 4), Int32(1) if coord(normal, k) > 0 else Int32(0))
        else:
            for k in range(hd - 1, -1, -1):
                if load[Int32](quadrant + UInt64(k * 4)) != (Int32(1) if coord(normal, k) > 0 else Int32(0)):
                    issharp = True
                    break
        if issharp:
            break
        facet = ptr(facet, FACET_next)
    mem_free(qh, quadrant, Int32(hd * 4))
    if tracing(qh, 3):
        fprintf(qh, 3001, cptr(ferr(qh)), cformat("qh_sharpnewfacets: %d\n"), Int32(bool_u32(issharp)))
    return bool_u32(issharp)


def vertex_bestdist(qh: UInt64, vertices: UInt64) raises QhullFailure -> Float64:
    """qh_vertex_bestdist: the minimum distance between two vertices of the set."""
    var vertex = Array[UInt64, 1](fill=0)
    var vertex2 = Array[UInt64, 1](fill=0)
    return vertex_bestdist2(qh, vertices, out_ptr(vertex), out_ptr(vertex2))


def vertex_bestdist2(qh: UInt64, vertices: UInt64, vertexp: SetOut, vertexp2: SetOut) raises QhullFailure -> Float64:
    """qh_vertex_bestdist2: the minimum distance between two vertices of the set, and the pair."""
    var bestvertex: UInt64 = 0
    var bestvertex2: UInt64 = 0
    var bestdist = REALmax
    var vertex_n = set_size(qh, vertices)
    for vertex_i in range(Int(vertex_n)):
        var vertex = elem(vertices, Int32(vertex_i))
        for k in range(vertex_i + 1, Int(vertex_n)):
            var vertexA = elem(vertices, Int32(k))
            var dist = pointdist(ptr(vertex, VERTEX_point), ptr(vertexA, VERTEX_point), -hull_dim(qh))
            if dist < bestdist:
                bestdist = dist
                bestvertex = vertex
                bestvertex2 = vertexA
    store[UInt64](out_addr(vertexp), bestvertex)
    store[UInt64](out_addr(vertexp2), bestvertex2)
    return sqrt(bestdist)


def voronoi_center(qh: UInt64, dim: Int32, points: UInt64) raises QhullFailure -> UInt64:
    """qh_voronoi_center: the Voronoi center (qh_memalloc'd, qh.center_size) of a simplex of dim+1
    points, chosen by qh_maxsimplex if points has more."""
    var center = mem_alloc(qh, i32(qh, QH_center_size))
    var size = set_size(qh, points)
    var simplex = Array[UInt64, 1](fill=points)
    if size == dim + 1:
        pass
    elif size < dim + 1:
        mem_free(qh, center, i32(qh, QH_center_size))
        fprintf(qh, 6025, cptr(ferr(qh)), cformat("qhull internal error (qh_voronoi_center):  need at least %d points to construct a Voronoi center\n"), Int32(dim + 1))
        errexit(qh, qh_ERRqhull)
    else:
        simplex[0] = set_temp(qh, dim + 1)
        maxsimplex(qh, dim, points, 0, 0, out_ptr(simplex))
    var point0 = load[UInt64](first_(simplex[0]))
    var gmcoord = ptr(qh, QH_gm_matrix)
    var gm_row = ptr(qh, QH_gm_row)
    for k in range(Int(dim)):
        store[UInt64](gm_row + UInt64(k * 8), gmcoord)
        var pointp = first_(simplex[0])
        while pointp and load[UInt64](pointp):
            var point = load[UInt64](pointp)
            pointp += 8
            if point != point0:
                store[Float64](gmcoord, coord(point, k) - coord(point0, k))
                gmcoord += 8
    var sum2row = gmcoord
    for i in range(Int(dim)):
        var sum2 = 0.0
        for k in range(Int(dim)):
            var diff = coord(row(gm_row, k), i)
            sum2 += diff * diff
        store[Float64](gmcoord, sum2)
        gmcoord += 8
    var nearzero = Array[UInt32, 1](fill=0)
    var infinite = Array[UInt32, 1](fill=0)
    var det = determinant(qh, gm_row, dim, out_ptr(nearzero))
    var factor = divzero(0.5, det, f64(qh, QH_MINdenom), out_ptr(infinite))
    if infinite[0]:
        for k in range(Int(dim) - 1, -1, -1):
            set_coord(center, k, qh_INFINITE)
        if i32(qh, QH_IStracing) != 0:
            printpoints(qh, ferr(qh), cstr("qh_voronoi_center: at infinity for "), simplex[0])
    else:
        for i in range(Int(dim)):
            gmcoord = ptr(qh, QH_gm_matrix)
            var sum2p = sum2row
            for k in range(Int(dim)):
                store[UInt64](gm_row + UInt64(k * 8), gmcoord)
                if k == i:
                    for _ in range(Int(dim)):
                        store[Float64](gmcoord, load[Float64](sum2p))
                        gmcoord += 8
                        sum2p += 8
                else:
                    var pointp = first_(simplex[0])
                    while pointp and load[UInt64](pointp):
                        var point = load[UInt64](pointp)
                        pointp += 8
                        if point != point0:
                            store[Float64](gmcoord, coord(point, k) - coord(point0, k))
                            gmcoord += 8
            set_coord(center, i, determinant(qh, gm_row, dim, out_ptr(nearzero)) * factor + coord(point0, i))
        if i32(qh, QH_IStracing) >= 3:
            fprintf(qh, 3061, cptr(ferr(qh)), cformat("qh_voronoi_center: det %2.2g factor %2.2g "), Float64(det), Float64(factor))
            # qh_printmatrix(qh, qh->ferr, "center:", &center, 1, dim)
            fprintf(qh, 9001, cptr(ferr(qh)), cformat("%s\n"), cformat("center:"))
            for k in range(Int(dim)):
                fprintf(qh, 9002, cptr(ferr(qh)), cformat("%6.3g "), Float64(coord(center, k)))
            fprintf(qh, 9003, cptr(ferr(qh)), cformat("\n"))
            if i32(qh, QH_IStracing) >= 5:
                printpoints(qh, ferr(qh), cstr("points"), simplex[0])
                var pointp = first_(simplex[0])
                while pointp and load[UInt64](pointp):
                    var point = load[UInt64](pointp)
                    pointp += 8
                    fprintf(qh, 8034, cptr(ferr(qh)), cformat("p%d dist %.2g, "), Int32(pointid(qh, point)), Float64(pointdist(point, center, dim)))
                fprintf(qh, 8035, cptr(ferr(qh)), cformat("\n"))
    if simplex[0] != points:
        set_tempfree(qh, out_ptr(simplex))
    return center
