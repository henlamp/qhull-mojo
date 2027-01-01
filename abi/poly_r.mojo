# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull poly_r.c: the C symbols, bodies in qhull/qhull_poly.mojo."""
from qhull_errors import jump_failure
from qhull_geom import checkflipped, point_id
from qhull_poly import (
    appendfacet, appendvertex, attachnewfacets, delfacet, deletevisible, facetintersect, gethash,
    getreplacement, makenewfacet, makenewplanes, makenew_nonsimplicial, makenew_simplicial, matchneighbor,
    matchnewfacets, matchvertices, newfacet, newridge, removefacet, removevertex, update_vertexneighbors,
    update_vertexneighbors_cone,
)
from qhull import maybe_at
from refs import CBool, Ref, Set
from structs import Facet, QhT, Ridge, Vertex


@export("qh_appendfacet")
def qh_appendfacet(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        appendfacet(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_appendvertex")
def qh_appendvertex(qh: Ref[QhT], vertex: Ref[Vertex]) abi("C"):
    try:
        appendvertex(qh, vertex)
    except failure:
        jump_failure(failure)


@export("qh_attachnewfacets")
def qh_attachnewfacets(qh: Ref[QhT]) abi("C"):
    try:
        attachnewfacets(qh)
    except failure:
        jump_failure(failure)


@export("qh_checkflipped")
def qh_checkflipped(qh: Ref[QhT], facet: Ref[Facet], distp: Ref[Float64], allerror: UInt32) abi("C") -> UInt32:
    try:
        return UInt32(checkflipped(qh, facet, maybe_at(distp), allerror != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_delfacet")
def qh_delfacet(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        delfacet(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_deletevisible")
def qh_deletevisible(qh: Ref[QhT]) abi("C"):
    try:
        deletevisible(qh)
    except failure:
        jump_failure(failure)


@export("qh_facetintersect")
def qh_facetintersect(
    qh: Ref[QhT], facet_a: Ref[Facet], facet_b: Ref[Facet], skip_a: Ref[Int32], skip_b: Ref[Int32], prepend: Int32
) abi("C") -> Set[Vertex]:
    try:
        return facetintersect(qh, facet_a, facet_b, skip_a[], skip_b[], prepend)
    except failure:
        jump_failure(failure)
    return None


@export("qh_gethash")
def qh_gethash(
    qh: Ref[QhT], hashsize: Int32, set: Set[NoneType], size: Int32, firstindex: Int32, skipelem: Ref[NoneType]
) abi("C") -> Int32:
    try:
        return gethash(qh, hashsize, set, size, firstindex, skipelem)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_getreplacement")
def qh_getreplacement(qh: Ref[QhT], visible: Ref[Facet]) abi("C") -> Ref[Facet]:
    try:
        return getreplacement(qh, visible)
    except failure:
        jump_failure(failure)
    return None


@export("qh_makenewfacet")
def qh_makenewfacet(
    qh: Ref[QhT], vertices: Set[Vertex], toporient: UInt32, horizon: Ref[Facet]
) abi("C") -> Ref[Facet]:
    try:
        return makenewfacet(qh, vertices, toporient != 0, horizon)
    except failure:
        jump_failure(failure)
    return None


@export("qh_makenewplanes")
def qh_makenewplanes(qh: Ref[QhT]) abi("C"):
    try:
        makenewplanes(qh)
    except failure:
        jump_failure(failure)


@export("qh_makenew_nonsimplicial")
def qh_makenew_nonsimplicial(
    qh: Ref[QhT], visible: Ref[Facet], apex: Ref[Vertex], numnew: Ref[Int32]
) abi("C") -> Ref[Facet]:
    try:
        return makenew_nonsimplicial(qh, visible, apex, numnew[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_makenew_simplicial")
def qh_makenew_simplicial(
    qh: Ref[QhT], visible: Ref[Facet], apex: Ref[Vertex], numnew: Ref[Int32]
) abi("C") -> Ref[Facet]:
    try:
        return makenew_simplicial(qh, visible, apex, numnew[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_matchneighbor")
def qh_matchneighbor(
    qh: Ref[QhT], newfacet: Ref[Facet], newskip: Int32, hashsize: Int32, hashcount: Ref[Int32]
) abi("C"):
    try:
        matchneighbor(qh, newfacet, newskip, hashsize, hashcount[])
    except failure:
        jump_failure(failure)


@export("qh_matchnewfacets")
def qh_matchnewfacets(qh: Ref[QhT]) abi("C") -> Float64:
    try:
        return matchnewfacets(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_matchvertices")
def qh_matchvertices(
    qh: Ref[QhT], firstindex: Int32, vertices_a: Set[Vertex], skip_a: Int32, vertices_b: Set[Vertex],
    skip_b: Ref[Int32], same: Ref[CBool]
) abi("C") -> UInt32:
    try:
        return UInt32(matchvertices(qh, firstindex, vertices_a, skip_a, vertices_b, skip_b[], same[]))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_newfacet")
def qh_newfacet(qh: Ref[QhT]) abi("C") -> Ref[Facet]:
    try:
        return newfacet(qh)
    except failure:
        jump_failure(failure)
    return None


@export("qh_newridge")
def qh_newridge(qh: Ref[QhT]) abi("C") -> Ref[Ridge]:
    try:
        return newridge(qh)
    except failure:
        jump_failure(failure)
    return None


@export("qh_pointid")
def qh_pointid(qh: Ref[QhT], point: Ref[Float64]) abi("C") -> Int32:
    return point_id(qh, point)


@export("qh_removefacet")
def qh_removefacet(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        removefacet(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_removevertex")
def qh_removevertex(qh: Ref[QhT], vertex: Ref[Vertex]) abi("C"):
    try:
        removevertex(qh, vertex)
    except failure:
        jump_failure(failure)


@export("qh_update_vertexneighbors")
def qh_update_vertexneighbors(qh: Ref[QhT]) abi("C"):
    try:
        update_vertexneighbors(qh)
    except failure:
        jump_failure(failure)


@export("qh_update_vertexneighbors_cone")
def qh_update_vertexneighbors_cone(qh: Ref[QhT]) abi("C"):
    try:
        update_vertexneighbors_cone(qh)
    except failure:
        jump_failure(failure)
