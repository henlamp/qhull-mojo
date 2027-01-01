# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull poly2_r.c: the C symbols, bodies in qhull/qhull_poly2.mojo (qh_delridge and
qh_delvertex in qhull_poly.mojo, qh_findbestlower, qh_findfacet_all, qh_nearvertex and qh_vertexneighbors
in qhull_geom.mojo)."""
from qhull_errors import jump_failure
from qhull_geom import findbestlower, findfacet_all, nearvertex, vertexneighbors
from qhull_poly import delridge, delvertex
from qhull_poly2 import (
    addfacetvertex, addhash, check_bestdist, check_maxout, check_output, check_point, check_points, checkconvex,
    checkfacet, checkflipped_all, checklists, checkpolygon, checkvertex, clearcenters, createsimplex,
    facet3vertex, findbestfacet, findgood, findgood_all, furthestnext, furthestout, infiniteloop, initbuild,
    initialhull, initialvertices, isvertex, makenewfacets, matchdupridge, nearcoplanar, newhashtable, newvertex,
    nextfacet2d, nextridge3d, opposite_vertex, outcoplanar, point_, point_add, pointfacet, pointvertex,
    prependfacet, printhashtable, printlists, replacefacetvertex, resetlists, setvoronoi_all, triangulate,
    triangulate_facet, triangulate_link, triangulate_mirror, triangulate_null, vertexintersect,
    vertexintersect_new, vertexsubset,
)
from qhull import maybe_at
from refs import CBool, Ref, Set
from structs import Facet, QhT, Ridge, Vertex


@export("qh_addfacetvertex")
def qh_addfacetvertex(qh: Ref[QhT], facet: Ref[Facet], newvertex: Ref[Vertex]) abi("C") -> UInt32:
    try:
        return UInt32(addfacetvertex(qh, facet, newvertex))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_addhash")
def qh_addhash(newelem: Ref[Facet], hashtable: Set[Facet], hashsize: Int32, hash: Int32) abi("C"):
    addhash(newelem, hashtable, hashsize, hash)


@export("qh_check_bestdist")
def qh_check_bestdist(qh: Ref[QhT]) abi("C"):
    try:
        check_bestdist(qh)
    except failure:
        jump_failure(failure)


@export("qh_check_maxout")
def qh_check_maxout(qh: Ref[QhT]) abi("C"):
    try:
        check_maxout(qh)
    except failure:
        jump_failure(failure)


@export("qh_check_output")
def qh_check_output(qh: Ref[QhT]) abi("C"):
    try:
        check_output(qh)
    except failure:
        jump_failure(failure)


@export("qh_check_point")
def qh_check_point(
    qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], maxoutside: Ref[Float64], maxdist: Ref[Float64],
    errfacet1: Ref[Ref[Facet]], errfacet2: Ref[Ref[Facet]], errcount: Ref[Int32]
) abi("C"):
    try:
        check_point(qh, point, facet, maxoutside[], maxdist[], errfacet1[], errfacet2[], errcount[])
    except failure:
        jump_failure(failure)


@export("qh_check_points")
def qh_check_points(qh: Ref[QhT]) abi("C"):
    try:
        check_points(qh)
    except failure:
        jump_failure(failure)


@export("qh_checkconvex")
def qh_checkconvex(qh: Ref[QhT], facetlist: Ref[Facet], fault: Int32) abi("C"):
    try:
        checkconvex(qh, facetlist, fault)
    except failure:
        jump_failure(failure)


@export("qh_checkfacet")
def qh_checkfacet(qh: Ref[QhT], facet: Ref[Facet], newmerge: UInt32, waserrorp: Ref[CBool]) abi("C"):
    try:
        checkfacet(qh, facet, newmerge != 0, waserrorp[])
    except failure:
        jump_failure(failure)


@export("qh_checkflipped_all")
def qh_checkflipped_all(qh: Ref[QhT], facetlist: Ref[Facet]) abi("C"):
    try:
        checkflipped_all(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_checklists")
def qh_checklists(qh: Ref[QhT], facetlist_in: Ref[Facet]) abi("C") -> UInt32:
    try:
        return UInt32(checklists(qh, facetlist_in))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_checkpolygon")
def qh_checkpolygon(qh: Ref[QhT], facetlist: Ref[Facet]) abi("C"):
    try:
        checkpolygon(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_checkvertex")
def qh_checkvertex(qh: Ref[QhT], vertex: Ref[Vertex], allchecks: UInt32, waserrorp: Ref[CBool]) abi("C"):
    try:
        checkvertex(qh, vertex, allchecks != 0, waserrorp[])
    except failure:
        jump_failure(failure)


@export("qh_clearcenters")
def qh_clearcenters(qh: Ref[QhT], type: Int32) abi("C"):
    try:
        clearcenters(qh, type)
    except failure:
        jump_failure(failure)


@export("qh_createsimplex")
def qh_createsimplex(qh: Ref[QhT], vertices: Set[Vertex]) abi("C"):
    try:
        createsimplex(qh, vertices)
    except failure:
        jump_failure(failure)


@export("qh_delridge")
def qh_delridge(qh: Ref[QhT], ridge: Ref[Ridge]) abi("C"):
    try:
        delridge(qh, ridge)
    except failure:
        jump_failure(failure)


@export("qh_delvertex")
def qh_delvertex(qh: Ref[QhT], vertex: Ref[Vertex]) abi("C"):
    try:
        delvertex(qh, vertex)
    except failure:
        jump_failure(failure)


@export("qh_facet3vertex")
def qh_facet3vertex(qh: Ref[QhT], facet: Ref[Facet]) abi("C") -> Set[Vertex]:
    try:
        return facet3vertex(qh, facet)
    except failure:
        jump_failure(failure)
    return None


@export("qh_findbestfacet")
def qh_findbestfacet(
    qh: Ref[QhT], point: Ref[Float64], bestoutside: UInt32, bestdist: Ref[Float64], isoutside: Ref[CBool]
) abi("C") -> Ref[Facet]:
    try:
        return findbestfacet(qh, point, bestoutside != 0, bestdist[], maybe_at(isoutside))
    except failure:
        jump_failure(failure)
    return None


@export("qh_findbestlower")
def qh_findbestlower(
    qh: Ref[QhT], upperfacet: Ref[Facet], point: Ref[Float64], bestdistp: Ref[Float64], numpart: Ref[Int32]
) abi("C") -> Ref[Facet]:
    try:
        return findbestlower(qh, upperfacet, point, bestdistp[], numpart[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_findfacet_all")
def qh_findfacet_all(
    qh: Ref[QhT], point: Ref[Float64], noupper: UInt32, bestdist: Ref[Float64], isoutside: Ref[CBool],
    numpart: Ref[Int32]
) abi("C") -> Ref[Facet]:
    try:
        return findfacet_all(qh, point, noupper != 0, bestdist[], maybe_at(isoutside), numpart[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_findgood")
def qh_findgood(qh: Ref[QhT], facetlist: Ref[Facet], goodhorizon: Int32) abi("C") -> Int32:
    try:
        return findgood(qh, facetlist, goodhorizon)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findgood_all")
def qh_findgood_all(qh: Ref[QhT], facetlist: Ref[Facet]) abi("C"):
    try:
        findgood_all(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_furthestnext")
def qh_furthestnext(qh: Ref[QhT]) abi("C"):
    try:
        furthestnext(qh)
    except failure:
        jump_failure(failure)


@export("qh_furthestout")
def qh_furthestout(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        furthestout(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_infiniteloop")
def qh_infiniteloop(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        infiniteloop(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_initbuild")
def qh_initbuild(qh: Ref[QhT]) abi("C"):
    try:
        initbuild(qh)
    except failure:
        jump_failure(failure)


@export("qh_initialhull")
def qh_initialhull(qh: Ref[QhT], vertices: Set[Vertex]) abi("C"):
    try:
        initialhull(qh, vertices)
    except failure:
        jump_failure(failure)


@export("qh_initialvertices")
def qh_initialvertices(
    qh: Ref[QhT], dim: Int32, maxpoints: Set[Float64], points: Ref[Float64], numpoints: Int32
) abi("C") -> Set[Vertex]:
    try:
        return initialvertices(qh, dim, maxpoints, points, numpoints)
    except failure:
        jump_failure(failure)
    return None


@export("qh_isvertex")
def qh_isvertex(point: Ref[Float64], vertices: Set[Vertex]) abi("C") -> Ref[Vertex]:
    return isvertex(point, vertices)


@export("qh_makenewfacets")
def qh_makenewfacets(qh: Ref[QhT], point: Ref[Float64]) abi("C") -> Ref[Vertex]:
    try:
        return makenewfacets(qh, point)
    except failure:
        jump_failure(failure)
    return None


@export("qh_matchdupridge")
def qh_matchdupridge(
    qh: Ref[QhT], atfacet: Ref[Facet], atskip: Int32, hashsize: Int32, hashcount: Ref[Int32]
) abi("C") -> Float64:
    try:
        return matchdupridge(qh, atfacet, atskip, hashsize, hashcount[])
    except failure:
        jump_failure(failure)
    return 0


@export("qh_nearcoplanar")
def qh_nearcoplanar(qh: Ref[QhT]) abi("C"):
    try:
        nearcoplanar(qh)
    except failure:
        jump_failure(failure)


@export("qh_nearvertex")
def qh_nearvertex(
    qh: Ref[QhT], facet: Ref[Facet], point: Ref[Float64], bestdistp: Ref[Float64]
) abi("C") -> Ref[Vertex]:
    try:
        return nearvertex(qh, facet, point, bestdistp[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_newhashtable")
def qh_newhashtable(qh: Ref[QhT], newsize: Int32) abi("C") -> Int32:
    try:
        return newhashtable(qh, newsize)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_newvertex")
def qh_newvertex(qh: Ref[QhT], point: Ref[Float64]) abi("C") -> Ref[Vertex]:
    try:
        return newvertex(qh, point)
    except failure:
        jump_failure(failure)
    return None


@export("qh_nextfacet2d")
def qh_nextfacet2d(facet: Ref[Facet], nextvertexp: Ref[Ref[Vertex]]) abi("C") -> Ref[Facet]:
    return nextfacet2d(facet, nextvertexp[])


@export("qh_nextridge3d")
def qh_nextridge3d(atridge: Ref[Ridge], facet: Ref[Facet], vertexp: Ref[Ref[Vertex]]) abi("C") -> Ref[Ridge]:
    return nextridge3d(atridge, facet, maybe_at(vertexp))


@export("qh_opposite_vertex")
def qh_opposite_vertex(qh: Ref[QhT], facet_a: Ref[Facet], neighbor: Ref[Facet]) abi("C") -> Ref[Vertex]:
    try:
        return opposite_vertex(qh, facet_a, neighbor)
    except failure:
        jump_failure(failure)
    return None


@export("qh_outcoplanar")
def qh_outcoplanar(qh: Ref[QhT]) abi("C"):
    try:
        outcoplanar(qh)
    except failure:
        jump_failure(failure)


@export("qh_point")
def qh_point(qh: Ref[QhT], id_in: Int32) abi("C") -> Ref[Float64]:
    try:
        return point_(qh, id_in)
    except failure:
        jump_failure(failure)
    return None


@export("qh_point_add")
def qh_point_add(qh: Ref[QhT], set: Set[NoneType], point: Ref[Float64], elem_: Ref[NoneType]) abi("C"):
    try:
        point_add(qh, set, point, elem_)
    except failure:
        jump_failure(failure)


@export("qh_pointfacet")
def qh_pointfacet(qh: Ref[QhT]) abi("C") -> Set[Facet]:
    try:
        return pointfacet(qh)
    except failure:
        jump_failure(failure)
    return None


@export("qh_pointvertex")
def qh_pointvertex(qh: Ref[QhT]) abi("C") -> Set[Vertex]:
    try:
        return pointvertex(qh)
    except failure:
        jump_failure(failure)
    return None


@export("qh_prependfacet")
def qh_prependfacet(qh: Ref[QhT], facet: Ref[Facet], facetlist: Ref[Ref[Facet]]) abi("C"):
    try:
        prependfacet(qh, facet, facetlist[])
    except failure:
        jump_failure(failure)


@export("qh_printhashtable")
def qh_printhashtable(qh: Ref[QhT], fp: Ref[NoneType]) abi("C"):
    try:
        printhashtable(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printlists")
def qh_printlists(qh: Ref[QhT]) abi("C"):
    try:
        printlists(qh)
    except failure:
        jump_failure(failure)


@export("qh_replacefacetvertex")
def qh_replacefacetvertex(qh: Ref[QhT], facet: Ref[Facet], oldvertex: Ref[Vertex], newvertex: Ref[Vertex]) abi("C"):
    try:
        replacefacetvertex(qh, facet, oldvertex, newvertex)
    except failure:
        jump_failure(failure)


@export("qh_resetlists")
def qh_resetlists(qh: Ref[QhT], stats: UInt32, reset_visible: UInt32) abi("C"):
    try:
        resetlists(qh, stats != 0, reset_visible != 0)
    except failure:
        jump_failure(failure)


@export("qh_setvoronoi_all")
def qh_setvoronoi_all(qh: Ref[QhT]) abi("C"):
    try:
        setvoronoi_all(qh)
    except failure:
        jump_failure(failure)


@export("qh_triangulate")
def qh_triangulate(qh: Ref[QhT]) abi("C"):
    try:
        triangulate(qh)
    except failure:
        jump_failure(failure)


@export("qh_triangulate_facet")
def qh_triangulate_facet(qh: Ref[QhT], facet_a: Ref[Facet], first_vertex: Ref[Ref[Vertex]]) abi("C"):
    try:
        triangulate_facet(qh, facet_a, first_vertex[])
    except failure:
        jump_failure(failure)


@export("qh_triangulate_link")
def qh_triangulate_link(
    qh: Ref[QhT], oldfacet_a: Ref[Facet], facet_a: Ref[Facet], oldfacet_b: Ref[Facet], facet_b: Ref[Facet]
) abi("C"):
    try:
        triangulate_link(qh, oldfacet_a, facet_a, oldfacet_b, facet_b)
    except failure:
        jump_failure(failure)


@export("qh_triangulate_mirror")
def qh_triangulate_mirror(qh: Ref[QhT], facet_a: Ref[Facet], facet_b: Ref[Facet]) abi("C"):
    try:
        triangulate_mirror(qh, facet_a, facet_b)
    except failure:
        jump_failure(failure)


@export("qh_triangulate_null")
def qh_triangulate_null(qh: Ref[QhT], facet_a: Ref[Facet]) abi("C"):
    try:
        triangulate_null(qh, facet_a)
    except failure:
        jump_failure(failure)


@export("qh_vertexintersect")
def qh_vertexintersect(qh: Ref[QhT], vertexset_a: Ref[Set[Vertex]], vertexset_b: Set[Vertex]) abi("C"):
    try:
        vertexintersect(qh, vertexset_a[], vertexset_b)
    except failure:
        jump_failure(failure)


@export("qh_vertexintersect_new")
def qh_vertexintersect_new(qh: Ref[QhT], vertexset_a: Set[Vertex], vertexset_b: Set[Vertex]) abi("C") -> Set[Vertex]:
    try:
        return vertexintersect_new(qh, vertexset_a, vertexset_b)
    except failure:
        jump_failure(failure)
    return None


@export("qh_vertexneighbors")
def qh_vertexneighbors(qh: Ref[QhT]) abi("C"):
    try:
        vertexneighbors(qh)
    except failure:
        jump_failure(failure)


@export("qh_vertexsubset")
def qh_vertexsubset(vertexset_a: Set[Vertex], vertexset_b: Set[Vertex]) abi("C") -> UInt32:
    return UInt32(vertexsubset(vertexset_a, vertexset_b))
