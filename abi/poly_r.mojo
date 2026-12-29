# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull poly_r.c: the C symbols, bodies in qhull/qhull_poly.mojo."""
from qhull_errors import jump_failure
from qhull_geom import checkflipped, point_id
from qhull_poly import (appendfacet, appendvertex, attachnewfacets, delfacet, deletevisible,
                        facetintersect, gethash, getreplacement, makenewfacet, makenewplanes, makenew_nonsimplicial,
                        makenew_simplicial, matchneighbor, matchnewfacets, matchvertices, newfacet, newridge,
                        removefacet, removevertex, update_vertexneighbors, update_vertexneighbors_cone)
from qhull import out_at, maybe_at


@export("qh_appendfacet")
def qh_appendfacet(qh: UInt64, facet: UInt64) abi("C"):
    try:
        appendfacet(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_appendvertex")
def qh_appendvertex(qh: UInt64, vertex: UInt64) abi("C"):
    try:
        appendvertex(qh, vertex)
    except failure:
        jump_failure(failure)


@export("qh_attachnewfacets")
def qh_attachnewfacets(qh: UInt64) abi("C"):
    try:
        attachnewfacets(qh)
    except failure:
        jump_failure(failure)


@export("qh_checkflipped")
def qh_checkflipped(qh: UInt64, facet: UInt64, distp: UInt64, allerror: UInt32) abi("C") -> UInt32:
    try:
        return checkflipped(qh, facet, maybe_at[Float64](distp), allerror)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_delfacet")
def qh_delfacet(qh: UInt64, facet: UInt64) abi("C"):
    try:
        delfacet(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_deletevisible")
def qh_deletevisible(qh: UInt64) abi("C"):
    try:
        deletevisible(qh)
    except failure:
        jump_failure(failure)


@export("qh_facetintersect")
def qh_facetintersect(qh: UInt64, facet_a: UInt64, facet_b: UInt64, skip_a: UInt64, skip_b: UInt64,
                      prepend: Int32) abi("C") -> UInt64:
    try:
        return facetintersect(qh, facet_a, facet_b, out_at[Int32](skip_a), out_at[Int32](skip_b), prepend)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_gethash")
def qh_gethash(qh: UInt64, hashsize: Int32, set: UInt64, size: Int32, firstindex: Int32,
               skipelem: UInt64) abi("C") -> Int32:
    try:
        return gethash(qh, hashsize, set, size, firstindex, skipelem)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_getreplacement")
def qh_getreplacement(qh: UInt64, visible: UInt64) abi("C") -> UInt64:
    try:
        return getreplacement(qh, visible)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_makenewfacet")
def qh_makenewfacet(qh: UInt64, vertices: UInt64, toporient: UInt32, horizon: UInt64) abi("C") -> UInt64:
    try:
        return makenewfacet(qh, vertices, toporient, horizon)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_makenewplanes")
def qh_makenewplanes(qh: UInt64) abi("C"):
    try:
        makenewplanes(qh)
    except failure:
        jump_failure(failure)


@export("qh_makenew_nonsimplicial")
def qh_makenew_nonsimplicial(qh: UInt64, visible: UInt64, apex: UInt64, numnew: UInt64) abi("C") -> UInt64:
    try:
        return makenew_nonsimplicial(qh, visible, apex, out_at[Int32](numnew))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_makenew_simplicial")
def qh_makenew_simplicial(qh: UInt64, visible: UInt64, apex: UInt64, numnew: UInt64) abi("C") -> UInt64:
    try:
        return makenew_simplicial(qh, visible, apex, out_at[Int32](numnew))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_matchneighbor")
def qh_matchneighbor(qh: UInt64, newfacet: UInt64, newskip: Int32, hashsize: Int32, hashcount: UInt64) abi("C"):
    try:
        matchneighbor(qh, newfacet, newskip, hashsize, out_at[Int32](hashcount))
    except failure:
        jump_failure(failure)


@export("qh_matchnewfacets")
def qh_matchnewfacets(qh: UInt64) abi("C") -> Float64:
    try:
        return matchnewfacets(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_matchvertices")
def qh_matchvertices(qh: UInt64, firstindex: Int32, vertices_a: UInt64, skip_a: Int32, vertices_b: UInt64,
                     skip_b: UInt64, same: UInt64) abi("C") -> UInt32:
    try:
        return matchvertices(qh, firstindex, vertices_a, skip_a, vertices_b, out_at[Int32](skip_b),
                             out_at[UInt32](same))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_newfacet")
def qh_newfacet(qh: UInt64) abi("C") -> UInt64:
    try:
        return newfacet(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_newridge")
def qh_newridge(qh: UInt64) abi("C") -> UInt64:
    try:
        return newridge(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_pointid")
def qh_pointid(qh: UInt64, point: UInt64) abi("C") -> Int32:
    return point_id(qh, point)


@export("qh_removefacet")
def qh_removefacet(qh: UInt64, facet: UInt64) abi("C"):
    try:
        removefacet(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_removevertex")
def qh_removevertex(qh: UInt64, vertex: UInt64) abi("C"):
    try:
        removevertex(qh, vertex)
    except failure:
        jump_failure(failure)


@export("qh_update_vertexneighbors")
def qh_update_vertexneighbors(qh: UInt64) abi("C"):
    try:
        update_vertexneighbors(qh)
    except failure:
        jump_failure(failure)


@export("qh_update_vertexneighbors_cone")
def qh_update_vertexneighbors_cone(qh: UInt64) abi("C"):
    try:
        update_vertexneighbors_cone(qh)
    except failure:
        jump_failure(failure)
