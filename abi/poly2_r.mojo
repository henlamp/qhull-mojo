# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull poly2_r.c: the C symbols, bodies in qhull/qhull_poly2.mojo (qh_delridge and
qh_delvertex in qhull_poly.mojo, qh_findbestlower, qh_findfacet_all, qh_nearvertex and qh_vertexneighbors
in qhull_geom.mojo)."""
from qhull_errors import jump_failure
from qhull_geom import (findbestlower, findfacet_all, nearvertex, vertexneighbors)
from qhull_poly import (delridge, delvertex)
from qhull_poly2 import (addfacetvertex, addhash, check_bestdist, check_maxout, check_output, check_point,
                         check_points, checkconvex, checkfacet, checkflipped_all, checklists, checkpolygon,
                         checkvertex, clearcenters, createsimplex, facet3vertex, findbestfacet, findgood, findgood_all,
                         furthestnext, furthestout, infiniteloop, initbuild, initialhull, initialvertices, isvertex,
                         makenewfacets, matchdupridge, nearcoplanar, newhashtable, newvertex, nextfacet2d, nextridge3d,
                         opposite_vertex, outcoplanar, point_, point_add, pointfacet, pointvertex, prependfacet,
                         printhashtable, printlists, replacefacetvertex, resetlists, setvoronoi_all, triangulate,
                         triangulate_facet, triangulate_link, triangulate_mirror, triangulate_null, vertexintersect,
                         vertexintersect_new, vertexsubset)
from qhull import out_at, maybe_at


@export("qh_addfacetvertex")
def qh_addfacetvertex(qh: UInt64, facet: UInt64, newvertex: UInt64) abi("C") -> UInt32:
    try:
        return addfacetvertex(qh, facet, newvertex)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_addhash")
def qh_addhash(newelem: UInt64, hashtable: UInt64, hashsize: Int32, hash: Int32) abi("C"):
    addhash(newelem, hashtable, hashsize, hash)


@export("qh_check_bestdist")
def qh_check_bestdist(qh: UInt64) abi("C"):
    try:
        check_bestdist(qh)
    except failure:
        jump_failure(failure)


@export("qh_check_maxout")
def qh_check_maxout(qh: UInt64) abi("C"):
    try:
        check_maxout(qh)
    except failure:
        jump_failure(failure)


@export("qh_check_output")
def qh_check_output(qh: UInt64) abi("C"):
    try:
        check_output(qh)
    except failure:
        jump_failure(failure)


@export("qh_check_point")
def qh_check_point(qh: UInt64, point: UInt64, facet: UInt64, maxoutside: UInt64,
                   maxdist: UInt64, errfacet1: UInt64, errfacet2: UInt64, errcount: UInt64) abi("C"):
    try:
        check_point(qh, point, facet, out_at[Float64](maxoutside), out_at[Float64](maxdist), out_at[UInt64](errfacet1),
                    out_at[UInt64](errfacet2), out_at[Int32](errcount))
    except failure:
        jump_failure(failure)


@export("qh_check_points")
def qh_check_points(qh: UInt64) abi("C"):
    try:
        check_points(qh)
    except failure:
        jump_failure(failure)


@export("qh_checkconvex")
def qh_checkconvex(qh: UInt64, facetlist: UInt64, fault: Int32) abi("C"):
    try:
        checkconvex(qh, facetlist, fault)
    except failure:
        jump_failure(failure)


@export("qh_checkfacet")
def qh_checkfacet(qh: UInt64, facet: UInt64, newmerge: UInt32, waserrorp: UInt64) abi("C"):
    try:
        checkfacet(qh, facet, newmerge, out_at[UInt32](waserrorp))
    except failure:
        jump_failure(failure)


@export("qh_checkflipped_all")
def qh_checkflipped_all(qh: UInt64, facetlist: UInt64) abi("C"):
    try:
        checkflipped_all(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_checklists")
def qh_checklists(qh: UInt64, facetlist_in: UInt64) abi("C") -> UInt32:
    try:
        return checklists(qh, facetlist_in)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_checkpolygon")
def qh_checkpolygon(qh: UInt64, facetlist: UInt64) abi("C"):
    try:
        checkpolygon(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_checkvertex")
def qh_checkvertex(qh: UInt64, vertex: UInt64, allchecks: UInt32, waserrorp: UInt64) abi("C"):
    try:
        checkvertex(qh, vertex, allchecks, out_at[UInt32](waserrorp))
    except failure:
        jump_failure(failure)


@export("qh_clearcenters")
def qh_clearcenters(qh: UInt64, type: Int32) abi("C"):
    try:
        clearcenters(qh, type)
    except failure:
        jump_failure(failure)


@export("qh_createsimplex")
def qh_createsimplex(qh: UInt64, vertices: UInt64) abi("C"):
    try:
        createsimplex(qh, vertices)
    except failure:
        jump_failure(failure)


@export("qh_delridge")
def qh_delridge(qh: UInt64, ridge: UInt64) abi("C"):
    try:
        delridge(qh, ridge)
    except failure:
        jump_failure(failure)


@export("qh_delvertex")
def qh_delvertex(qh: UInt64, vertex: UInt64) abi("C"):
    try:
        delvertex(qh, vertex)
    except failure:
        jump_failure(failure)


@export("qh_facet3vertex")
def qh_facet3vertex(qh: UInt64, facet: UInt64) abi("C") -> UInt64:
    try:
        return facet3vertex(qh, facet)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findbestfacet")
def qh_findbestfacet(qh: UInt64, point: UInt64, bestoutside: UInt32, bestdist: UInt64,
                     isoutside: UInt64) abi("C") -> UInt64:
    try:
        return findbestfacet(qh, point, bestoutside, out_at[Float64](bestdist), maybe_at[UInt32](isoutside))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findbestlower")
def qh_findbestlower(qh: UInt64, upperfacet: UInt64, point: UInt64, bestdistp: UInt64,
                     numpart: UInt64) abi("C") -> UInt64:
    try:
        return findbestlower(qh, upperfacet, point, out_at[Float64](bestdistp), out_at[Int32](numpart))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findfacet_all")
def qh_findfacet_all(qh: UInt64, point: UInt64, noupper: UInt32, bestdist: UInt64,
                     isoutside: UInt64, numpart: UInt64) abi("C") -> UInt64:
    try:
        return findfacet_all(qh, point, noupper, out_at[Float64](bestdist), maybe_at[UInt32](isoutside),
                             out_at[Int32](numpart))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findgood")
def qh_findgood(qh: UInt64, facetlist: UInt64, goodhorizon: Int32) abi("C") -> Int32:
    try:
        return findgood(qh, facetlist, goodhorizon)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findgood_all")
def qh_findgood_all(qh: UInt64, facetlist: UInt64) abi("C"):
    try:
        findgood_all(qh, facetlist)
    except failure:
        jump_failure(failure)


@export("qh_furthestnext")
def qh_furthestnext(qh: UInt64) abi("C"):
    try:
        furthestnext(qh)
    except failure:
        jump_failure(failure)


@export("qh_furthestout")
def qh_furthestout(qh: UInt64, facet: UInt64) abi("C"):
    try:
        furthestout(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_infiniteloop")
def qh_infiniteloop(qh: UInt64, facet: UInt64) abi("C"):
    try:
        infiniteloop(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_initbuild")
def qh_initbuild(qh: UInt64) abi("C"):
    try:
        initbuild(qh)
    except failure:
        jump_failure(failure)


@export("qh_initialhull")
def qh_initialhull(qh: UInt64, vertices: UInt64) abi("C"):
    try:
        initialhull(qh, vertices)
    except failure:
        jump_failure(failure)


@export("qh_initialvertices")
def qh_initialvertices(qh: UInt64, dim: Int32, maxpoints: UInt64, points: UInt64, numpoints: Int32) abi("C") -> UInt64:
    try:
        return initialvertices(qh, dim, maxpoints, points, numpoints)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_isvertex")
def qh_isvertex(point: UInt64, vertices: UInt64) abi("C") -> UInt64:
    return isvertex(point, vertices)


@export("qh_makenewfacets")
def qh_makenewfacets(qh: UInt64, point: UInt64) abi("C") -> UInt64:
    try:
        return makenewfacets(qh, point)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_matchdupridge")
def qh_matchdupridge(qh: UInt64, atfacet: UInt64, atskip: Int32, hashsize: Int32,
                     hashcount: UInt64) abi("C") -> Float64:
    try:
        return matchdupridge(qh, atfacet, atskip, hashsize, out_at[Int32](hashcount))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_nearcoplanar")
def qh_nearcoplanar(qh: UInt64) abi("C"):
    try:
        nearcoplanar(qh)
    except failure:
        jump_failure(failure)


@export("qh_nearvertex")
def qh_nearvertex(qh: UInt64, facet: UInt64, point: UInt64, bestdistp: UInt64) abi("C") -> UInt64:
    try:
        return nearvertex(qh, facet, point, out_at[Float64](bestdistp))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_newhashtable")
def qh_newhashtable(qh: UInt64, newsize: Int32) abi("C") -> Int32:
    try:
        return newhashtable(qh, newsize)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_newvertex")
def qh_newvertex(qh: UInt64, point: UInt64) abi("C") -> UInt64:
    try:
        return newvertex(qh, point)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_nextfacet2d")
def qh_nextfacet2d(facet: UInt64, nextvertexp: UInt64) abi("C") -> UInt64:
    return nextfacet2d(facet, out_at[UInt64](nextvertexp))


@export("qh_nextridge3d")
def qh_nextridge3d(atridge: UInt64, facet: UInt64, vertexp: UInt64) abi("C") -> UInt64:
    return nextridge3d(atridge, facet, maybe_at[UInt64](vertexp))


@export("qh_opposite_vertex")
def qh_opposite_vertex(qh: UInt64, facet_a: UInt64, neighbor: UInt64) abi("C") -> UInt64:
    try:
        return opposite_vertex(qh, facet_a, neighbor)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_outcoplanar")
def qh_outcoplanar(qh: UInt64) abi("C"):
    try:
        outcoplanar(qh)
    except failure:
        jump_failure(failure)


@export("qh_point")
def qh_point(qh: UInt64, id_in: Int32) abi("C") -> UInt64:
    try:
        return point_(qh, id_in)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_point_add")
def qh_point_add(qh: UInt64, set: UInt64, point: UInt64, elem_: UInt64) abi("C"):
    try:
        point_add(qh, set, point, elem_)
    except failure:
        jump_failure(failure)


@export("qh_pointfacet")
def qh_pointfacet(qh: UInt64) abi("C") -> UInt64:
    try:
        return pointfacet(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_pointvertex")
def qh_pointvertex(qh: UInt64) abi("C") -> UInt64:
    try:
        return pointvertex(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_prependfacet")
def qh_prependfacet(qh: UInt64, facet: UInt64, facetlist: UInt64) abi("C"):
    try:
        prependfacet(qh, facet, out_at[UInt64](facetlist))
    except failure:
        jump_failure(failure)


@export("qh_printhashtable")
def qh_printhashtable(qh: UInt64, fp: UInt64) abi("C"):
    try:
        printhashtable(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printlists")
def qh_printlists(qh: UInt64) abi("C"):
    try:
        printlists(qh)
    except failure:
        jump_failure(failure)


@export("qh_replacefacetvertex")
def qh_replacefacetvertex(qh: UInt64, facet: UInt64, oldvertex: UInt64, newvertex: UInt64) abi("C"):
    try:
        replacefacetvertex(qh, facet, oldvertex, newvertex)
    except failure:
        jump_failure(failure)


@export("qh_resetlists")
def qh_resetlists(qh: UInt64, stats: UInt32, reset_visible: UInt32) abi("C"):
    try:
        resetlists(qh, stats, reset_visible)
    except failure:
        jump_failure(failure)


@export("qh_setvoronoi_all")
def qh_setvoronoi_all(qh: UInt64) abi("C"):
    try:
        setvoronoi_all(qh)
    except failure:
        jump_failure(failure)


@export("qh_triangulate")
def qh_triangulate(qh: UInt64) abi("C"):
    try:
        triangulate(qh)
    except failure:
        jump_failure(failure)


@export("qh_triangulate_facet")
def qh_triangulate_facet(qh: UInt64, facet_a: UInt64, first_vertex: UInt64) abi("C"):
    try:
        triangulate_facet(qh, facet_a, out_at[UInt64](first_vertex))
    except failure:
        jump_failure(failure)


@export("qh_triangulate_link")
def qh_triangulate_link(qh: UInt64, oldfacet_a: UInt64, facet_a: UInt64, oldfacet_b: UInt64, facet_b: UInt64) abi("C"):
    try:
        triangulate_link(qh, oldfacet_a, facet_a, oldfacet_b, facet_b)
    except failure:
        jump_failure(failure)


@export("qh_triangulate_mirror")
def qh_triangulate_mirror(qh: UInt64, facet_a: UInt64, facet_b: UInt64) abi("C"):
    try:
        triangulate_mirror(qh, facet_a, facet_b)
    except failure:
        jump_failure(failure)


@export("qh_triangulate_null")
def qh_triangulate_null(qh: UInt64, facet_a: UInt64) abi("C"):
    try:
        triangulate_null(qh, facet_a)
    except failure:
        jump_failure(failure)


@export("qh_vertexintersect")
def qh_vertexintersect(qh: UInt64, vertexset_a: UInt64, vertexset_b: UInt64) abi("C"):
    try:
        vertexintersect(qh, out_at[UInt64](vertexset_a), vertexset_b)
    except failure:
        jump_failure(failure)


@export("qh_vertexintersect_new")
def qh_vertexintersect_new(qh: UInt64, vertexset_a: UInt64, vertexset_b: UInt64) abi("C") -> UInt64:
    try:
        return vertexintersect_new(qh, vertexset_a, vertexset_b)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_vertexneighbors")
def qh_vertexneighbors(qh: UInt64) abi("C"):
    try:
        vertexneighbors(qh)
    except failure:
        jump_failure(failure)


@export("qh_vertexsubset")
def qh_vertexsubset(vertexset_a: UInt64, vertexset_b: UInt64) abi("C") -> UInt32:
    return vertexsubset(vertexset_a, vertexset_b)
