# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI exports for qhull_user."""
from qhull_errors import jump_failure
from qhull_user import (errexit_impl, errprint, new_qhull, new_qhull_run,
                        printfacetlist, printhelp_degenerate, printhelp_internal, printhelp_narrowhull,
                        printhelp_singular, printhelp_topology, printhelp_wide, user_memsizes)


@export("qh_new_qhull")
def qh_new_qhull(qh: UInt64, dim: Int32, numpoints: Int32, points: UInt64, ismalloc: UInt32,
                 qhull_cmd: UInt64, outfile: UInt64, errfile: UInt64) abi("C") -> Int32:
    return new_qhull(qh, dim, numpoints, points, ismalloc, qhull_cmd, outfile, errfile)


@export("qhm_compat_run_native")
def qhm_compat_run_native(qh: UInt64, dim: Int32, numpoints: Int32, points: UInt64,
                          ismalloc: UInt32, command: UInt64, outfile: UInt64) abi("C") -> Int32:
    try:
        new_qhull_run(qh, dim, numpoints, points, ismalloc, command, outfile)
        return 0
    except failure:
        return failure.code


@export("qh_errexit")
def qh_errexit(qh: UInt64, exitcode: Int32, facet: UInt64, ridge: UInt64) abi("C"):
    try:
        errexit_impl(qh, exitcode, facet, ridge)
    except failure:
        jump_failure(failure)


@export("qh_errprint")
def qh_errprint(qh: UInt64, string: UInt64, atfacet: UInt64, otherfacet: UInt64, atridge: UInt64,
                atvertex: UInt64) abi("C"):
    try:
        errprint(qh, string, atfacet, otherfacet, atridge, atvertex)
    except failure:
        jump_failure(failure)


@export("qh_printfacetlist")
def qh_printfacetlist(qh: UInt64, facetlist: UInt64, facets: UInt64, printall: UInt32) abi("C"):
    try:
        printfacetlist(qh, facetlist, facets, printall)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_degenerate")
def qh_printhelp_degenerate(qh: UInt64, fp: UInt64) abi("C"):
    try:
        printhelp_degenerate(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_internal")
def qh_printhelp_internal(qh: UInt64, fp: UInt64) abi("C"):
    try:
        printhelp_internal(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_narrowhull")
def qh_printhelp_narrowhull(qh: UInt64, fp: UInt64, minangle: Float64) abi("C"):
    try:
        printhelp_narrowhull(qh, fp, minangle)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_singular")
def qh_printhelp_singular(qh: UInt64, fp: UInt64) abi("C"):
    try:
        printhelp_singular(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_topology")
def qh_printhelp_topology(qh: UInt64, fp: UInt64) abi("C"):
    try:
        printhelp_topology(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_printhelp_wide")
def qh_printhelp_wide(qh: UInt64, fp: UInt64) abi("C"):
    try:
        printhelp_wide(qh, fp)
    except failure:
        jump_failure(failure)


@export("qh_user_memsizes")
def qh_user_memsizes(qh: UInt64) abi("C"):
    user_memsizes(qh)
