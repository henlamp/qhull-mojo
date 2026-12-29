# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull geom_r.c: the C symbols, bodies in qhull/qhull_geom.mojo."""
from qhull_errors import jump_failure
from qhull_geom import (backnormal, distplane, findbest, findbesthorizon, findbestnew, gausselim, getangle,
                        getcenter, getcentrum, getdistance, normalize2, projectpoint, setfacetplane,
                        sethyperplane_det, sethyperplane_gauss)
from qhull import out_at, maybe_at


@export("qh_distplane")
def qh_distplane(qh: UInt64, point: UInt64, facet: UInt64, dist: UInt64) abi("C"):
    try:
        distplane(qh, point, facet, out_at[Float64](dist))
    except failure:
        jump_failure(failure)


@export("qh_findbest")
def qh_findbest(qh: UInt64, point: UInt64, startfacet: UInt64, bestoutside: UInt32, isnewfacets: UInt32,
                noupper: UInt32, dist: UInt64, isoutside: UInt64, numpart: UInt64) abi("C") -> UInt64:
    try:
        return findbest(qh, point, startfacet, bestoutside, isnewfacets, noupper, out_at[Float64](dist), maybe_at[UInt32](isoutside),
                        out_at[Int32](numpart))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findbesthorizon")
def qh_findbesthorizon(qh: UInt64, ischeckmax: UInt32, point: UInt64, startfacet: UInt64, noupper: UInt32,
                       bestdist: UInt64, numpart: UInt64) abi("C") -> UInt64:
    try:
        return findbesthorizon(qh, ischeckmax, point, startfacet, noupper, out_at[Float64](bestdist),
                               out_at[Int32](numpart))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_findbestnew")
def qh_findbestnew(qh: UInt64, point: UInt64, startfacet: UInt64, dist: UInt64, bestoutside: UInt32,
                   isoutside: UInt64, numpart: UInt64) abi("C") -> UInt64:
    try:
        return findbestnew(qh, point, startfacet, out_at[Float64](dist), bestoutside, maybe_at[UInt32](isoutside),
                           out_at[Int32](numpart))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_backnormal")
def qh_backnormal(qh: UInt64, rows: UInt64, numrow: Int32, numcol: Int32, sign: UInt32, normal: UInt64,
                  nearzero: UInt64) abi("C"):
    try:
        backnormal(qh, rows, numrow, numcol, sign, normal, out_at[UInt32](nearzero))
    except failure:
        jump_failure(failure)


@export("qh_gausselim")
def qh_gausselim(qh: UInt64, rows: UInt64, numrow: Int32, numcol: Int32, sign: UInt64, nearzero: UInt64) abi("C"):
    try:
        gausselim(qh, rows, numrow, numcol, out_at[UInt32](sign), out_at[UInt32](nearzero))
    except failure:
        jump_failure(failure)


@export("qh_getangle")
def qh_getangle(qh: UInt64, vect1: UInt64, vect2: UInt64) abi("C") -> Float64:
    try:
        return getangle(qh, vect1, vect2)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_getcenter")
def qh_getcenter(qh: UInt64, vertices: UInt64) abi("C") -> UInt64:
    try:
        return getcenter(qh, vertices)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_getcentrum")
def qh_getcentrum(qh: UInt64, facet: UInt64) abi("C") -> UInt64:
    try:
        return getcentrum(qh, facet)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_getdistance")
def qh_getdistance(qh: UInt64, facet: UInt64, neighbor: UInt64, mindist: UInt64, maxdist: UInt64) abi("C") -> Float64:
    try:
        return getdistance(qh, facet, neighbor, out_at[Float64](mindist), out_at[Float64](maxdist))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_normalize")
def qh_normalize(qh: UInt64, normal: UInt64, dim: Int32, toporient: UInt32) abi("C"):
    try:
        normalize2(qh, normal, dim, toporient, 0, 0)
    except failure:
        jump_failure(failure)


@export("qh_normalize2")
def qh_normalize2(qh: UInt64, normal: UInt64, dim: Int32, toporient: UInt32, minnorm: UInt64,
                  ismin: UInt64) abi("C"):
    try:
        normalize2(qh, normal, dim, toporient, minnorm, ismin)
    except failure:
        jump_failure(failure)


@export("qh_projectpoint")
def qh_projectpoint(qh: UInt64, point: UInt64, facet: UInt64, dist: Float64) abi("C") -> UInt64:
    try:
        return projectpoint(qh, point, facet, dist)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_setfacetplane")
def qh_setfacetplane(qh: UInt64, facet: UInt64) abi("C"):
    try:
        setfacetplane(qh, facet)
    except failure:
        jump_failure(failure)


@export("qh_sethyperplane_det")
def qh_sethyperplane_det(qh: UInt64, dim: Int32, rows: UInt64, point0: UInt64, toporient: UInt32, normal: UInt64,
                         offset: UInt64, nearzero: UInt64) abi("C"):
    try:
        sethyperplane_det(qh, dim, rows, point0, toporient, normal, out_at[Float64](offset), out_at[UInt32](nearzero))
    except failure:
        jump_failure(failure)


@export("qh_sethyperplane_gauss")
def qh_sethyperplane_gauss(qh: UInt64, dim: Int32, rows: UInt64, point0: UInt64, toporient: UInt32,
                           normal: UInt64, offset: UInt64, nearzero: UInt64) abi("C"):
    try:
        sethyperplane_gauss(qh, dim, rows, point0, toporient, normal, out_at[Float64](offset), out_at[UInt32](nearzero))
    except failure:
        jump_failure(failure)
