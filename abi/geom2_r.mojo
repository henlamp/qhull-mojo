# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull geom2_r.c: the C symbols, bodies in qhull/qhull_geom2.mojo."""
from qhull_errors import jump_failure
from qhull_geom2 import (copypoints, crossproduct, determinant, detjoggle, detmaxoutside, detroundoff,
                         detsimplex, distnorm, distround, divzero, facetarea, facetarea_simplex, facetcenter,
                         findgooddist, furthestnewvertex, furthestvertex, getarea, gram_schmidt, inthresholds,
                         joggleinput, maxabsval, maxmin, maxouter, maxsimplex, minabsval, mindiff,
                         orientoutside, outerinner, pointdist, printmatrix, printpoints, projectinput,
                         projectpoints, rotateinput, rotatepoints, scaleinput, scalelast, scalepoints,
                         setdelaunay, sethalfspace, sethalfspace_all, sharpnewfacets, vertex_bestdist,
                         vertex_bestdist2, voronoi_center)
from qhull_poly import bool_u32
from qhull import out_at, maybe_at


@export("qh_copypoints")
def qh_copypoints(qh: UInt64, points: UInt64, numpoints: Int32, dimension: Int32) abi("C") -> UInt64:
    try:
        return copypoints(qh, points, numpoints, dimension)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_crossproduct")
def qh_crossproduct(dim: Int32, vec_a: UInt64, vec_b: UInt64, vec_c: UInt64) abi("C"):
    crossproduct(dim, vec_a, vec_b, vec_c)


@export("qh_determinant")
def qh_determinant(qh: UInt64, rows: UInt64, dim: Int32, nearzero: UInt64) abi("C") -> Float64:
    try:
        return determinant(qh, rows, dim, out_at[UInt32](nearzero))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_detjoggle")
def qh_detjoggle(qh: UInt64, points: UInt64, numpoints: Int32, dimension: Int32) abi("C") -> Float64:
    try:
        return detjoggle(qh, points, numpoints, dimension)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_detmaxoutside")
def qh_detmaxoutside(qh: UInt64) abi("C"):
    try:
        detmaxoutside(qh)
    except failure:
        jump_failure(failure)


@export("qh_detroundoff")
def qh_detroundoff(qh: UInt64) abi("C"):
    try:
        detroundoff(qh)
    except failure:
        jump_failure(failure)


@export("qh_detsimplex")
def qh_detsimplex(qh: UInt64, apex: UInt64, points: UInt64, dim: Int32, nearzero: UInt64) abi("C") -> Float64:
    try:
        return detsimplex(qh, apex, points, dim, out_at[UInt32](nearzero))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_distnorm")
def qh_distnorm(dim: Int32, point: UInt64, normal: UInt64, offsetp: UInt64) abi("C") -> Float64:
    return distnorm(dim, point, normal, out_at[Float64](offsetp))


@export("qh_distround")
def qh_distround(qh: UInt64, dimension: Int32, maxabs: Float64, maxsumabs: Float64) abi("C") -> Float64:
    try:
        return distround(qh, dimension, maxabs, maxsumabs)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_divzero")
def qh_divzero(numer: Float64, denom: Float64, mindenom1: Float64, zerodiv: UInt64) abi("C") -> Float64:
    return divzero(numer, denom, mindenom1, out_at[UInt32](zerodiv))


@export("qh_facetarea")
def qh_facetarea(qh: UInt64, facet: UInt64) abi("C") -> Float64:
    try:
        return facetarea(qh, facet)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_facetarea_simplex")
def qh_facetarea_simplex(qh: UInt64, dim: Int32, apex: UInt64, vertices: UInt64, notvertex: UInt64, toporient: UInt32,
                         normal: UInt64, offset: UInt64) abi("C") -> Float64:
    try:
        return facetarea_simplex(qh, dim, apex, vertices, notvertex, toporient, normal, offset)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_facetcenter")
def qh_facetcenter(qh: UInt64, vertices: UInt64) abi("C") -> UInt64:
    try:
        return facetcenter(qh, vertices)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findgooddist")
def qh_findgooddist(qh: UInt64, point: UInt64, facetA: UInt64, distp: UInt64, facetlist: UInt64) abi("C") -> UInt64:
    try:
        return findgooddist(qh, point, facetA, out_at[Float64](distp), out_at[UInt64](facetlist))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_furthestnewvertex")
def qh_furthestnewvertex(qh: UInt64, unvisited: UInt32, facet: UInt64, maxdistp: UInt64) abi("C") -> UInt64:
    try:
        return furthestnewvertex(qh, unvisited, facet, out_at[Float64](maxdistp))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_furthestvertex")
def qh_furthestvertex(qh: UInt64, facetA: UInt64, facetB: UInt64, maxdistp: UInt64, mindistp: UInt64) abi("C") -> UInt64:
    try:
        return furthestvertex(qh, facetA, facetB, out_at[Float64](maxdistp), out_at[Float64](mindistp))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_getarea")
def qh_getarea(qh: UInt64, facetlist: UInt64) abi("C"):
    try:
        getarea(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_gram_schmidt")
def qh_gram_schmidt(qh: UInt64, dim: Int32, rows: UInt64) abi("C") -> UInt32:
    return bool_u32(gram_schmidt(qh, dim, rows))


@export("qh_inthresholds")
def qh_inthresholds(qh: UInt64, normal: UInt64, angle: UInt64) abi("C") -> UInt32:
    return bool_u32(inthresholds(qh, normal, maybe_at[Float64](angle)))


@export("qh_joggleinput")
def qh_joggleinput(qh: UInt64) abi("C"):
    try:
        joggleinput(qh)
    except failure:
        jump_failure(failure)


@export("qh_maxabsval")
def qh_maxabsval(normal: UInt64, dim: Int32) abi("C") -> UInt64:
    return maxabsval(normal, dim)


@export("qh_maxmin")
def qh_maxmin(qh: UInt64, points: UInt64, numpoints: Int32, dimension: Int32) abi("C") -> UInt64:
    try:
        return maxmin(qh, points, numpoints, dimension)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_maxouter")
def qh_maxouter(qh: UInt64) abi("C") -> Float64:
    try:
        return maxouter(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_maxsimplex")
def qh_maxsimplex(qh: UInt64, dim: Int32, maxpoints: UInt64, points: UInt64, numpoints: Int32, simplex: UInt64) abi("C"):
    try:
        maxsimplex(qh, dim, maxpoints, points, numpoints, out_at[UInt64](simplex))
    except failure:
        jump_failure(failure)


@export("qh_minabsval")
def qh_minabsval(normal: UInt64, dim: Int32) abi("C") -> Float64:
    return minabsval(normal, dim)


@export("qh_mindiff")
def qh_mindiff(vec_a: UInt64, vec_b: UInt64, dim: Int32) abi("C") -> Int32:
    return mindiff(vec_a, vec_b, dim)


@export("qh_orientoutside")
def qh_orientoutside(qh: UInt64, facet: UInt64) abi("C") -> UInt32:
    try:
        return orientoutside(qh, facet)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_outerinner")
def qh_outerinner(qh: UInt64, facet: UInt64, outerplane: UInt64, innerplane: UInt64) abi("C"):
    try:
        outerinner(qh, facet, maybe_at[Float64](outerplane), maybe_at[Float64](innerplane))
    except failure:
        jump_failure(failure)


@export("qh_pointdist")
def qh_pointdist(point1: UInt64, point2: UInt64, dim: Int32) abi("C") -> Float64:
    return pointdist(point1, point2, dim)


@export("qh_printmatrix")
def qh_printmatrix(qh: UInt64, fp: UInt64, string: UInt64, rows: UInt64, numrow: Int32, numcol: Int32) abi("C"):
    try:
        printmatrix(qh, fp, string, rows, numrow, numcol)
    except failure:
        jump_failure(failure)


@export("qh_printpoints")
def qh_printpoints(qh: UInt64, fp: UInt64, string: UInt64, points: UInt64) abi("C"):
    try:
        printpoints(qh, fp, string, points)
    except failure:
        jump_failure(failure)


@export("qh_projectinput")
def qh_projectinput(qh: UInt64) abi("C"):
    try:
        projectinput(qh)
    except failure:
        jump_failure(failure)


@export("qh_projectpoints")
def qh_projectpoints(qh: UInt64, project: UInt64, n: Int32, points: UInt64, numpoints: Int32, dim: Int32,
                     newpoints: UInt64, newdim: Int32) abi("C"):
    try:
        projectpoints(qh, project, n, points, numpoints, dim, newpoints, newdim)
    except failure:
        jump_failure(failure)


@export("qh_rotateinput")
def qh_rotateinput(qh: UInt64, rows: UInt64) abi("C"):
    try:
        rotateinput(qh, rows)
    except failure:
        jump_failure(failure)


@export("qh_rotatepoints")
def qh_rotatepoints(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, rows: UInt64) abi("C"):
    try:
        rotatepoints(qh, points, numpoints, dim, rows)
    except failure:
        jump_failure(failure)


@export("qh_scaleinput")
def qh_scaleinput(qh: UInt64) abi("C"):
    try:
        scaleinput(qh)
    except failure:
        jump_failure(failure)


@export("qh_scalelast")
def qh_scalelast(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, low: Float64, high: Float64,
                 newhigh: Float64) abi("C"):
    try:
        scalelast(qh, points, numpoints, dim, low, high, newhigh)
    except failure:
        jump_failure(failure)


@export("qh_scalepoints")
def qh_scalepoints(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, newlows: UInt64, newhighs: UInt64) abi("C"):
    try:
        scalepoints(qh, points, numpoints, dim, newlows, newhighs)
    except failure:
        jump_failure(failure)


@export("qh_setdelaunay")
def qh_setdelaunay(qh: UInt64, dim: Int32, count: Int32, points: UInt64) abi("C"):
    try:
        setdelaunay(qh, dim, count, points)
    except failure:
        jump_failure(failure)


@export("qh_sethalfspace")
def qh_sethalfspace(qh: UInt64, dim: Int32, coords: UInt64, nextp: UInt64, normal: UInt64, offset: UInt64,
                    feasible: UInt64) abi("C") -> UInt32:
    try:
        return sethalfspace(qh, dim, coords, out_at[UInt64](nextp), normal, offset, feasible)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_sethalfspace_all")
def qh_sethalfspace_all(qh: UInt64, dim: Int32, count: Int32, halfspaces: UInt64, feasible: UInt64) abi("C") -> UInt64:
    try:
        return sethalfspace_all(qh, dim, count, halfspaces, feasible)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_sharpnewfacets")
def qh_sharpnewfacets(qh: UInt64) abi("C") -> UInt32:
    try:
        return sharpnewfacets(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_vertex_bestdist")
def qh_vertex_bestdist(qh: UInt64, vertices: UInt64) abi("C") -> Float64:
    try:
        return vertex_bestdist(qh, vertices)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_vertex_bestdist2")
def qh_vertex_bestdist2(qh: UInt64, vertices: UInt64, vertexp: UInt64, vertexp2: UInt64) abi("C") -> Float64:
    try:
        return vertex_bestdist2(qh, vertices, out_at[UInt64](vertexp), out_at[UInt64](vertexp2))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_voronoi_center")
def qh_voronoi_center(qh: UInt64, dim: Int32, points: UInt64) abi("C") -> UInt64:
    try:
        return voronoi_center(qh, dim, points)
    except failure:
        jump_failure(failure)
    return 0
