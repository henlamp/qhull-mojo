# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull geom_r.c: the C symbols, bodies in qhull/qhull_geom.mojo."""
from qhull_errors import jump_failure
from qhull_geom import (
    backnormal, distplane, findbest, findbesthorizon, findbestnew, gausselim, getangle, getcenter, getcentrum,
    getdistance, normalize2, projectpoint, setfacetplane, sethyperplane_det, sethyperplane_gauss,
)
from qhull import maybe_at
from refs import CBool, Ref, Set
from structs import Facet, QhT, Vertex


@export("qh_distplane")
def qh_distplane(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], dist: Ref[Float64]) abi("C"):
    try:
        distplane(qh, point, facet, dist[])
    except failure:
        jump_failure(failure)


@export("qh_findbest")
def qh_findbest(
    qh: Ref[QhT], point: Ref[Float64], startfacet: Ref[Facet], bestoutside: UInt32, isnewfacets: UInt32,
    noupper: UInt32, dist: Ref[Float64], isoutside: Ref[CBool], numpart: Ref[Int32]
) abi("C") -> Ref[Facet]:
    try:
        return findbest(
            qh, point, startfacet, bestoutside != 0, isnewfacets != 0, noupper != 0, dist[], maybe_at(isoutside),
            numpart[]
        )
    except failure:
        jump_failure(failure)
    return None


@export("qh_findbesthorizon")
def qh_findbesthorizon(
    qh: Ref[QhT], ischeckmax: UInt32, point: Ref[Float64], startfacet: Ref[Facet], noupper: UInt32,
    bestdist: Ref[Float64], numpart: Ref[Int32]
) abi("C") -> Ref[Facet]:
    try:
        return findbesthorizon(qh, ischeckmax != 0, point, startfacet, noupper != 0, bestdist[], numpart[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_findbestnew")
def qh_findbestnew(
    qh: Ref[QhT], point: Ref[Float64], startfacet: Ref[Facet], dist: Ref[Float64], bestoutside: UInt32,
    isoutside: Ref[CBool], numpart: Ref[Int32]
) abi("C") -> Ref[Facet]:
    try:
        return findbestnew(qh, point, startfacet, dist[], bestoutside != 0, maybe_at(isoutside), numpart[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_backnormal")
def qh_backnormal(
    qh: Ref[QhT], rows: Ref[Ref[Float64]], numrow: Int32, numcol: Int32, sign: UInt32, normal: Ref[Float64],
    nearzero: Ref[CBool]
) abi("C"):
    try:
        backnormal(qh, rows, numrow, numcol, sign != 0, normal, nearzero[])
    except failure:
        jump_failure(failure)


@export("qh_gausselim")
def qh_gausselim(
    qh: Ref[QhT], rows: Ref[Ref[Float64]], numrow: Int32, numcol: Int32, sign: Ref[CBool], nearzero: Ref[CBool]
) abi("C"):
    try:
        gausselim(qh, rows, numrow, numcol, sign[], nearzero[])
    except failure:
        jump_failure(failure)


@export("qh_getangle")
def qh_getangle(qh: Ref[QhT], vect1: Ref[Float64], vect2: Ref[Float64]) abi("C") -> Float64:
    try:
        return getangle(qh, vect1, vect2)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_getcenter")
def qh_getcenter(qh: Ref[QhT], vertices: Set[Vertex]) abi("C") -> Ref[Float64]:
    try:
        return getcenter(qh, vertices)
    except failure:
        jump_failure(failure)
    return None


@export("qh_getcentrum")
def qh_getcentrum(qh: Ref[QhT], facet: Ref[Facet]) abi("C") -> Ref[Float64]:
    try:
        return getcentrum(qh, facet)
    except failure:
        jump_failure(failure)
    return None


@export("qh_getdistance")
def qh_getdistance(
    qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], mindist: Ref[Float64], maxdist: Ref[Float64]
) abi("C") -> Float64:
    try:
        return getdistance(qh, facet, neighbor, mindist[], maxdist[])
    except failure:
        jump_failure(failure)
    return 0


@export("qh_normalize")
def qh_normalize(qh: Ref[QhT], normal: Ref[Float64], dim: Int32, toporient: UInt32) abi("C"):
    try:
        normalize2(qh, normal, dim, toporient != 0, None, None)
    except failure:
        jump_failure(failure)


@export("qh_normalize2")
def qh_normalize2(
    qh: Ref[QhT], normal: Ref[Float64], dim: Int32, toporient: UInt32, minnorm: Ref[Float64], ismin: Ref[CBool]
) abi("C"):
    try:
        normalize2(qh, normal, dim, toporient != 0, minnorm, ismin)
    except failure:
        jump_failure(failure)


@export("qh_projectpoint")
def qh_projectpoint(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], dist: Float64) abi("C") -> Ref[Float64]:
    try:
        return projectpoint(qh, point, facet, dist)
    except failure:
        jump_failure(failure)
    return None


@export("qh_setfacetplane")
def qh_setfacetplane(qh: Ref[QhT], facet: Ref[Facet]) abi("C"):
    try:
        setfacetplane(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_sethyperplane_det")
def qh_sethyperplane_det(
    qh: Ref[QhT], dim: Int32, rows: Ref[Ref[Float64]], point0: Ref[Float64], toporient: UInt32,
    normal: Ref[Float64], offset: Ref[Float64], nearzero: Ref[CBool]
) abi("C"):
    try:
        sethyperplane_det(qh, dim, rows, point0, toporient != 0, normal, offset[], nearzero[])
    except failure:
        jump_failure(failure)


@export("qh_sethyperplane_gauss")
def qh_sethyperplane_gauss(
    qh: Ref[QhT], dim: Int32, rows: Ref[Ref[Float64]], point0: Ref[Float64], toporient: UInt32,
    normal: Ref[Float64], offset: Ref[Float64], nearzero: Ref[CBool]
) abi("C"):
    try:
        sethyperplane_gauss(qh, dim, rows, point0, toporient != 0, normal, offset[], nearzero[])
    except failure:
        jump_failure(failure)
