# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull geom2_r.c: the C symbols, bodies in qhull/qhull_geom2.mojo."""
from qhull_errors import jump_failure
from qhull_geom2 import (
    copypoints, crossproduct, determinant, detjoggle, detmaxoutside, detroundoff, detsimplex, distnorm,
    distround, divzero, facetarea, facetarea_simplex, facetcenter, findgooddist, furthestnewvertex,
    furthestvertex, getarea, gram_schmidt, inthresholds, joggleinput, maxabsval, maxmin, maxouter, maxsimplex,
    minabsval, mindiff, orientoutside, outerinner, pointdist, printmatrix, printpoints, projectinput,
    projectpoints, rotateinput, rotatepoints, scaleinput, scalelast, scalepoints, setdelaunay, sethalfspace,
    sethalfspace_all, sharpnewfacets, vertex_bestdist, vertex_bestdist2, voronoi_center,
)
from qhull import maybe_at
from refs import CBool, Ref, Set
from structs import Facet, QhT, Vertex


@export("qh_copypoints")
def qh_copypoints(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dimension: Int32) abi("C") -> Ref[Float64]:
    try:
        return copypoints(qh, points, numpoints, dimension)
    except failure:
        jump_failure(failure)
    return None


@export("qh_crossproduct")
def qh_crossproduct(dim: Int32, vec_a: Ref[Float64], vec_b: Ref[Float64], vec_c: Ref[Float64]) abi("C"):
    crossproduct(dim, vec_a, vec_b, vec_c)


@export("qh_determinant")
def qh_determinant(qh: Ref[QhT], rows: Ref[Ref[Float64]], dim: Int32, nearzero: Ref[CBool]) abi("C") -> Float64:
    try:
        return determinant(qh, rows, dim, nearzero[])
    except failure:
        jump_failure(failure)
    return 0


@export("qh_detjoggle")
def qh_detjoggle(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dimension: Int32) abi("C") -> Float64:
    try:
        return detjoggle(qh, points, numpoints, dimension)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_detmaxoutside")
def qh_detmaxoutside(qh: Ref[QhT]) abi("C"):
    try:
        detmaxoutside(qh)
    except failure:
        jump_failure(failure)


@export("qh_detroundoff")
def qh_detroundoff(qh: Ref[QhT]) abi("C"):
    try:
        detroundoff(qh)
    except failure:
        jump_failure(failure)


@export("qh_detsimplex")
def qh_detsimplex(
    qh: Ref[QhT], apex: Ref[Float64], points: Set[Float64], dim: Int32, nearzero: Ref[CBool]
) abi("C") -> Float64:
    try:
        return detsimplex(qh, apex, points, dim, nearzero[])
    except failure:
        jump_failure(failure)
    return 0


@export("qh_distnorm")
def qh_distnorm(dim: Int32, point: Ref[Float64], normal: Ref[Float64], offsetp: Ref[Float64]) abi("C") -> Float64:
    return distnorm(dim, point, normal, offsetp[])


@export("qh_distround")
def qh_distround(qh: Ref[QhT], dimension: Int32, maxabs: Float64, maxsumabs: Float64) abi("C") -> Float64:
    try:
        return distround(qh, dimension, maxabs, maxsumabs)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_divzero")
def qh_divzero(numer: Float64, denom: Float64, mindenom1: Float64, zerodiv: Ref[CBool]) abi("C") -> Float64:
    return divzero(numer, denom, mindenom1, zerodiv[])


@export("qh_facetarea")
def qh_facetarea(qh: Ref[QhT], facet: Ref[Facet]) abi("C") -> Float64:
    try:
        return facetarea(qh, facet)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_facetarea_simplex")
def qh_facetarea_simplex(
    qh: Ref[QhT], dim: Int32, apex: Ref[Float64], vertices: Set[Vertex], notvertex: Ref[Vertex], toporient: UInt32,
    normal: Ref[Float64], offset: Ref[Float64]
) abi("C") -> Float64:
    try:
        return facetarea_simplex(qh, dim, apex, vertices, notvertex, toporient != 0, normal, offset)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_facetcenter")
def qh_facetcenter(qh: Ref[QhT], vertices: Set[Vertex]) abi("C") -> Ref[Float64]:
    try:
        return facetcenter(qh, vertices)
    except failure:
        jump_failure(failure)
    return None


@export("qh_findgooddist")
def qh_findgooddist(
    qh: Ref[QhT], point: Ref[Float64], facetA: Ref[Facet], distp: Ref[Float64], facetlist: Ref[Ref[Facet]]
) abi("C") -> Ref[Facet]:
    try:
        return findgooddist(qh, point, facetA, distp[], facetlist[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_furthestnewvertex")
def qh_furthestnewvertex(
    qh: Ref[QhT], unvisited: UInt32, facet: Ref[Facet], maxdistp: Ref[Float64]
) abi("C") -> Ref[Vertex]:
    try:
        return furthestnewvertex(qh, unvisited, facet, maxdistp[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_furthestvertex")
def qh_furthestvertex(
    qh: Ref[QhT], facetA: Ref[Facet], facetB: Ref[Facet], maxdistp: Ref[Float64], mindistp: Ref[Float64]
) abi("C") -> Ref[Vertex]:
    try:
        return furthestvertex(qh, facetA, facetB, maxdistp[], mindistp[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_getarea")
def qh_getarea(qh: Ref[QhT], facetlist: Ref[Facet]) abi("C"):
    try:
        getarea(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_gram_schmidt")
def qh_gram_schmidt(qh: Ref[QhT], dim: Int32, rows: Ref[Ref[Float64]]) abi("C") -> UInt32:
    return UInt32(gram_schmidt(qh, dim, rows))


@export("qh_inthresholds")
def qh_inthresholds(qh: Ref[QhT], normal: Ref[Float64], angle: Ref[Float64]) abi("C") -> UInt32:
    return UInt32(inthresholds(qh, normal, maybe_at(angle)))


@export("qh_joggleinput")
def qh_joggleinput(qh: Ref[QhT]) abi("C"):
    try:
        joggleinput(qh)
    except failure:
        jump_failure(failure)


@export("qh_maxabsval")
def qh_maxabsval(normal: Ref[Float64], dim: Int32) abi("C") -> Ref[Float64]:
    return maxabsval(normal, dim)


@export("qh_maxmin")
def qh_maxmin(qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dimension: Int32) abi("C") -> Set[Float64]:
    try:
        return maxmin(qh, points, numpoints, dimension)
    except failure:
        jump_failure(failure)
    return None


@export("qh_maxouter")
def qh_maxouter(qh: Ref[QhT]) abi("C") -> Float64:
    try:
        return maxouter(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_maxsimplex")
def qh_maxsimplex(
    qh: Ref[QhT], dim: Int32, maxpoints: Set[Float64], points: Ref[Float64], numpoints: Int32,
    simplex: Ref[Set[Float64]]
) abi("C"):
    try:
        maxsimplex(qh, dim, maxpoints, points, numpoints, simplex[])
    except failure:
        jump_failure(failure)


@export("qh_minabsval")
def qh_minabsval(normal: Ref[Float64], dim: Int32) abi("C") -> Float64:
    return minabsval(normal, dim)


@export("qh_mindiff")
def qh_mindiff(vec_a: Ref[Float64], vec_b: Ref[Float64], dim: Int32) abi("C") -> Int32:
    return mindiff(vec_a, vec_b, dim)


@export("qh_orientoutside")
def qh_orientoutside(qh: Ref[QhT], facet: Ref[Facet]) abi("C") -> UInt32:
    try:
        return UInt32(orientoutside(qh, facet))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_outerinner")
def qh_outerinner(qh: Ref[QhT], facet: Ref[Facet], outerplane: Ref[Float64], innerplane: Ref[Float64]) abi("C"):
    try:
        outerinner(qh, facet, maybe_at(outerplane), maybe_at(innerplane))
    except failure:
        jump_failure(failure)


@export("qh_pointdist")
def qh_pointdist(point1: Ref[Float64], point2: Ref[Float64], dim: Int32) abi("C") -> Float64:
    return pointdist(point1, point2, dim)


@export("qh_printmatrix")
def qh_printmatrix(
    qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], rows: Ref[Ref[Float64]], numrow: Int32, numcol: Int32
) abi("C"):
    try:
        printmatrix(qh, fp, string, rows, numrow, numcol)
    except failure:
        jump_failure(failure)


@export("qh_printpoints")
def qh_printpoints(qh: Ref[QhT], fp: Ref[NoneType], string: Ref[UInt8], points: Set[Float64]) abi("C"):
    try:
        printpoints(qh, fp, string, points)
    except failure:
        jump_failure(failure)


@export("qh_projectinput")
def qh_projectinput(qh: Ref[QhT]) abi("C"):
    try:
        projectinput(qh)
    except failure:
        jump_failure(failure)


@export("qh_projectpoints")
def qh_projectpoints(
    qh: Ref[QhT], project: Ref[Int8], n: Int32, points: Ref[Float64], numpoints: Int32, dim: Int32,
    newpoints: Ref[Float64], newdim: Int32
) abi("C"):
    try:
        projectpoints(qh, project, n, points, numpoints, dim, newpoints, newdim)
    except failure:
        jump_failure(failure)


@export("qh_rotateinput")
def qh_rotateinput(qh: Ref[QhT], rows: Ref[Ref[Float64]]) abi("C"):
    try:
        rotateinput(qh, rows)
    except failure:
        jump_failure(failure)


@export("qh_rotatepoints")
def qh_rotatepoints(
    qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dim: Int32, rows: Ref[Ref[Float64]]
) abi("C"):
    try:
        rotatepoints(qh, points, numpoints, dim, rows)
    except failure:
        jump_failure(failure)


@export("qh_scaleinput")
def qh_scaleinput(qh: Ref[QhT]) abi("C"):
    try:
        scaleinput(qh)
    except failure:
        jump_failure(failure)


@export("qh_scalelast")
def qh_scalelast(
    qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dim: Int32, low: Float64, high: Float64, newhigh: Float64
) abi("C"):
    try:
        scalelast(qh, points, numpoints, dim, low, high, newhigh)
    except failure:
        jump_failure(failure)


@export("qh_scalepoints")
def qh_scalepoints(
    qh: Ref[QhT], points: Ref[Float64], numpoints: Int32, dim: Int32, newlows: Ref[Float64], newhighs: Ref[Float64]
) abi("C"):
    try:
        scalepoints(qh, points, numpoints, dim, newlows, newhighs)
    except failure:
        jump_failure(failure)


@export("qh_setdelaunay")
def qh_setdelaunay(qh: Ref[QhT], dim: Int32, count: Int32, points: Ref[Float64]) abi("C"):
    try:
        setdelaunay(qh, dim, count, points)
    except failure:
        jump_failure(failure)


@export("qh_sethalfspace")
def qh_sethalfspace(
    qh: Ref[QhT], dim: Int32, coords: Ref[Float64], nextp: Ref[Ref[Float64]], normal: Ref[Float64],
    offset: Ref[Float64], feasible: Ref[Float64]
) abi("C") -> UInt32:
    try:
        return UInt32(sethalfspace(qh, dim, coords, nextp[], normal, offset, feasible))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_sethalfspace_all")
def qh_sethalfspace_all(
    qh: Ref[QhT], dim: Int32, count: Int32, halfspaces: Ref[Float64], feasible: Ref[Float64]
) abi("C") -> Ref[Float64]:
    try:
        return sethalfspace_all(qh, dim, count, halfspaces, feasible)
    except failure:
        jump_failure(failure)
    return None


@export("qh_sharpnewfacets")
def qh_sharpnewfacets(qh: Ref[QhT]) abi("C") -> UInt32:
    try:
        return UInt32(sharpnewfacets(qh))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_vertex_bestdist")
def qh_vertex_bestdist(qh: Ref[QhT], vertices: Set[Vertex]) abi("C") -> Float64:
    try:
        return vertex_bestdist(qh, vertices)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_vertex_bestdist2")
def qh_vertex_bestdist2(
    qh: Ref[QhT], vertices: Set[Vertex], vertexp: Ref[Ref[Vertex]], vertexp2: Ref[Ref[Vertex]]
) abi("C") -> Float64:
    try:
        return vertex_bestdist2(qh, vertices, vertexp[], vertexp2[])
    except failure:
        jump_failure(failure)
    return 0


@export("qh_voronoi_center")
def qh_voronoi_center(qh: Ref[QhT], dim: Int32, points: Set[Float64]) abi("C") -> Ref[Float64]:
    try:
        return voronoi_center(qh, dim, points)
    except failure:
        jump_failure(failure)
    return None
