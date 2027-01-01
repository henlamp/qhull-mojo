# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI exports for qhull_libqhull and its restartable build steps."""
from qhull_errors import jump_failure
from qhull_libqhull import (
    addpoint, build_withrestart, buildcone, buildcone_mergepinched, buildcone_onlygood, buildhull, buildtracing,
    errexit2, findhorizon, joggle_restart, nextfurthest, partitionall, partitioncoplanar, partitionpoint,
    partitionvisible, printsummary, qhull,
)
from qhull import value_at
from refs import Ref, Set
from structs import Facet, QhT, Vertex


@export("qh_addpoint")
def qh_addpoint(qh: Ref[QhT], furthest: Ref[Float64], facet_in: Ref[Facet], checkdist: UInt32) abi("C") -> UInt32:
    try:
        return UInt32(addpoint(qh, furthest, facet_in, checkdist != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_build_withrestart")
def qh_build_withrestart(qh: Ref[QhT]) abi("C"):
    try:
        build_withrestart(qh)
    except failure:
        jump_failure(failure)


@export("qh_buildcone")
def qh_buildcone(
    qh: Ref[QhT], furthest: Ref[Float64], facet: Ref[Facet], goodhorizon: Int32, retryfacet: Ref[Ref[Facet]]
) abi("C") -> Ref[Vertex]:
    try:
        return buildcone(qh, furthest, facet, goodhorizon, retryfacet[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_buildcone_mergepinched")
def qh_buildcone_mergepinched(
    qh: Ref[QhT], apex: Ref[Vertex], facet: Ref[Facet], retryfacet: Ref[Ref[Facet]]
) abi("C") -> UInt32:
    try:
        return UInt32(buildcone_mergepinched(qh, apex, facet, retryfacet[]))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_buildcone_onlygood")
def qh_buildcone_onlygood(qh: Ref[QhT], apex: Ref[Vertex], goodhorizon: Int32) abi("C") -> UInt32:
    try:
        return UInt32(buildcone_onlygood(qh, apex, goodhorizon))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_buildhull")
def qh_buildhull(qh: Ref[QhT]) abi("C"):
    try:
        buildhull(qh)
    except failure:
        jump_failure(failure)


@export("qh_buildtracing")
def qh_buildtracing(qh: Ref[QhT], furthest: Ref[Float64], facet: Ref[Facet]) abi("C"):
    try:
        buildtracing(qh, furthest, facet)
    except failure:
        jump_failure(failure)


@export("qh_errexit2")
def qh_errexit2(qh: Ref[QhT], exitcode: Int32, facet: Ref[Facet], otherfacet: Ref[Facet]) abi("C"):
    try:
        errexit2(qh, exitcode, facet, otherfacet)
    except failure:
        jump_failure(failure)


@export("qh_findhorizon")
def qh_findhorizon(
    qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], goodvisible: Ref[Int32], goodhorizon: Ref[Int32]
) abi("C"):
    try:
        findhorizon(qh, point, facet, goodvisible[], goodhorizon[])
    except failure:
        jump_failure(failure)


@export("qh_joggle_restart")
def qh_joggle_restart(qh: Ref[QhT], reason: Ref[UInt8]) abi("C"):
    try:
        joggle_restart(qh, reason)
    except failure:
        jump_failure(failure)


@export("qh_nextfurthest")
def qh_nextfurthest(qh: Ref[QhT], visible: Ref[Ref[Facet]]) abi("C") -> Ref[Float64]:
    try:
        return nextfurthest(qh, visible[])
    except failure:
        jump_failure(failure)
    return None


@export("qh_partitionall")
def qh_partitionall(qh: Ref[QhT], vertices: Set[Vertex], points: Ref[Float64], numpoints: Int32) abi("C"):
    try:
        partitionall(qh, vertices, points, numpoints)
    except failure:
        jump_failure(failure)


@export("qh_partitioncoplanar")
def qh_partitioncoplanar(
    qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet], dist: Ref[Float64], allnew: UInt32
) abi("C"):
    try:
        partitioncoplanar(qh, point, facet, value_at(dist), allnew != 0)
    except failure:
        jump_failure(failure)


@export("qh_partitionpoint")
def qh_partitionpoint(qh: Ref[QhT], point: Ref[Float64], facet: Ref[Facet]) abi("C"):
    try:
        partitionpoint(qh, point, facet)
    except failure:
        jump_failure(failure)


@export("qh_partitionvisible")
def qh_partitionvisible(qh: Ref[QhT], allpoints: UInt32, numoutside: Ref[Int32]) abi("C"):
    try:
        partitionvisible(qh, allpoints != 0, numoutside[])
    except failure:
        jump_failure(failure)


@export("qh_printsummary")
def qh_printsummary(qh: Ref[QhT], fp: Ref[NoneType]) abi("C"):
    try:
        printsummary(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_qhull")
def qh_qhull(qh: Ref[QhT]) abi("C"):
    try:
        qhull(qh)
    except failure:
        jump_failure(failure)
