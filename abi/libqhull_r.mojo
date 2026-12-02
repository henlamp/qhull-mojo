# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI exports for qhull_libqhull and its restartable build steps."""
from qhull_errors import jump_failure
from qhull_libqhull import (addpoint, build_withrestart, buildcone,
                            buildcone_mergepinched, buildcone_onlygood, buildhull, buildtracing, errexit2, findhorizon,
                            joggle_restart, nextfurthest, partitionall, partitioncoplanar, partitionpoint,
                            partitionvisible, printsummary, qhull)
from qhull_poly import bool_u32
from qhull import out_at


@export("qh_addpoint")
def qh_addpoint(qh: UInt64, furthest: UInt64, facet_in: UInt64, checkdist: UInt32) abi("C") -> UInt32:
    try:
        return bool_u32(addpoint(qh, furthest, facet_in, checkdist != 0))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_build_withrestart")
def qh_build_withrestart(qh: UInt64) abi("C"):
    try:
        build_withrestart(qh)
    except failure:
        jump_failure(failure)


@export("qh_buildcone")
def qh_buildcone(qh: UInt64, furthest: UInt64, facet: UInt64, goodhorizon: Int32,
                 retryfacet: UInt64) abi("C") -> UInt64:
    try:
        return buildcone(qh, furthest, facet, goodhorizon, out_at[UInt64](retryfacet))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_buildcone_mergepinched")
def qh_buildcone_mergepinched(qh: UInt64, apex: UInt64, facet: UInt64, retryfacet: UInt64) abi("C") -> UInt32:
    try:
        return bool_u32(buildcone_mergepinched(qh, apex, facet, out_at[UInt64](retryfacet)))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_buildcone_onlygood")
def qh_buildcone_onlygood(qh: UInt64, apex: UInt64, goodhorizon: Int32) abi("C") -> UInt32:
    try:
        return bool_u32(buildcone_onlygood(qh, apex, goodhorizon))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_buildhull")
def qh_buildhull(qh: UInt64) abi("C"):
    try:
        buildhull(qh)
    except failure:
        jump_failure(failure)


@export("qh_buildtracing")
def qh_buildtracing(qh: UInt64, furthest: UInt64, facet: UInt64) abi("C"):
    try:
        buildtracing(qh, furthest, facet)
    except failure:
        jump_failure(failure)


@export("qh_errexit2")
def qh_errexit2(qh: UInt64, exitcode: Int32, facet: UInt64, otherfacet: UInt64) abi("C"):
    try:
        errexit2(qh, exitcode, facet, otherfacet)
    except failure:
        jump_failure(failure)


@export("qh_findhorizon")
def qh_findhorizon(qh: UInt64, point: UInt64, facet: UInt64, goodvisible: UInt64, goodhorizon: UInt64) abi("C"):
    try:
        findhorizon(qh, point, facet, out_at[Int32](goodvisible), out_at[Int32](goodhorizon))
    except failure:
        jump_failure(failure)


@export("qh_joggle_restart")
def qh_joggle_restart(qh: UInt64, reason: UInt64) abi("C"):
    try:
        joggle_restart(qh, reason)
    except failure:
        jump_failure(failure)


@export("qh_nextfurthest")
def qh_nextfurthest(qh: UInt64, visible: UInt64) abi("C") -> UInt64:
    try:
        return nextfurthest(qh, out_at[UInt64](visible))
    except failure:
        jump_failure(failure)
    return 0


@export("qh_partitionall")
def qh_partitionall(qh: UInt64, vertices: UInt64, points: UInt64, numpoints: Int32) abi("C"):
    try:
        partitionall(qh, vertices, points, numpoints)
    except failure:
        jump_failure(failure)


@export("qh_partitioncoplanar")
def qh_partitioncoplanar(qh: UInt64, point: UInt64, facet: UInt64, dist: UInt64, allnew: UInt32) abi("C"):
    try:
        partitioncoplanar(qh, point, facet, dist, allnew)
    except failure:
        jump_failure(failure)


@export("qh_partitionpoint")
def qh_partitionpoint(qh: UInt64, point: UInt64, facet: UInt64) abi("C"):
    try:
        partitionpoint(qh, point, facet)
    except failure:
        jump_failure(failure)


@export("qh_partitionvisible")
def qh_partitionvisible(qh: UInt64, allpoints: UInt32, numoutside: UInt64) abi("C"):
    try:
        partitionvisible(qh, allpoints, out_at[Int32](numoutside))
    except failure:
        jump_failure(failure)


@export("qh_printsummary")
def qh_printsummary(qh: UInt64, fp: UInt64) abi("C"):
    try:
        printsummary(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_qhull")
def qh_qhull(qh: UInt64) abi("C"):
    try:
        qhull(qh)
    except failure:
        jump_failure(failure)
