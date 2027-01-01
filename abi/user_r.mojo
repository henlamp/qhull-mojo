# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI exports for qhull_user."""
from qhull_errors import jump_failure
from qhull_user import (
    errexit_impl, errprint, new_qhull, new_qhull_run, printfacetlist, printhelp_degenerate, printhelp_internal,
    printhelp_narrowhull, printhelp_singular, printhelp_topology, printhelp_wide, user_memsizes,
)
from refs import Ref, Set
from structs import Facet, QhT, Ridge, Vertex


@export("qh_new_qhull")
def qh_new_qhull(
    qh: Ref[QhT], dim: Int32, numpoints: Int32, points: Ref[Float64], ismalloc: UInt32, qhull_cmd: Ref[UInt8],
    outfile: Ref[NoneType], errfile: Ref[NoneType]
) abi("C") -> Int32:
    return new_qhull(qh, dim, numpoints, points, ismalloc != 0, qhull_cmd, outfile, errfile)


@export("qhm_compat_run_native")
def qhm_compat_run_native(
    qh: Ref[QhT], dim: Int32, numpoints: Int32, points: Ref[Float64], ismalloc: UInt32, command: Ref[UInt8],
    outfile: Ref[NoneType]
) abi("C") -> Int32:
    try:
        new_qhull_run(qh, dim, numpoints, points, ismalloc, command, outfile)
        return 0
    except failure:
        return failure.code


@export("qh_errexit")
def qh_errexit(qh: Ref[QhT], exitcode: Int32, facet: Ref[Facet], ridge: Ref[Ridge]) abi("C"):
    try:
        errexit_impl(qh, exitcode, facet, ridge)
    except failure:
        jump_failure(failure)


@export("qh_errprint")
def qh_errprint(
    qh: Ref[QhT], string: Ref[UInt8], atfacet: Ref[Facet], otherfacet: Ref[Facet], atridge: Ref[Ridge],
    atvertex: Ref[Vertex]
) abi("C"):
    try:
        errprint(qh, string, atfacet, otherfacet, atridge, atvertex)
    except failure:
        jump_failure(failure)


@export("qh_printfacetlist")
def qh_printfacetlist(qh: Ref[QhT], facetlist: Ref[Facet], facets: Set[Facet], printall: UInt32) abi("C"):
    try:
        printfacetlist(qh, facetlist, facets, printall != 0)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_degenerate")
def qh_printhelp_degenerate(qh: Ref[QhT], fp: Ref[NoneType]) abi("C"):
    try:
        printhelp_degenerate(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_internal")
def qh_printhelp_internal(qh: Ref[QhT], fp: Ref[NoneType]) abi("C"):
    try:
        printhelp_internal(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_narrowhull")
def qh_printhelp_narrowhull(qh: Ref[QhT], fp: Ref[NoneType], minangle: Float64) abi("C"):
    try:
        printhelp_narrowhull(qh, fp, minangle)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_singular")
def qh_printhelp_singular(qh: Ref[QhT], fp: Ref[NoneType]) abi("C"):
    try:
        printhelp_singular(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_topology")
def qh_printhelp_topology(qh: Ref[QhT], fp: Ref[NoneType]) abi("C"):
    try:
        printhelp_topology(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_wide")
def qh_printhelp_wide(qh: Ref[QhT], fp: Ref[NoneType]) abi("C"):
    try:
        printhelp_wide(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_user_memsizes")
def qh_user_memsizes(qh: Ref[QhT]) abi("C"):
    user_memsizes(qh)
