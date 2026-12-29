# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""C ABI exports for qhull_global."""
from qhull_errors import jump_failure
from qhull import maybe_at
from qhull_global import appendprint, checkflags, clear_outputflags, clock, freebuffers, freebuild, freeqhull, \
    init_A, init_B, init_qhull_command, initflags, initqhull_buffers, initqhull_globals, initqhull_mem, \
    initqhull_outputflags, initqhull_start, initqhull_start2, initthresholds, lib_check, option, zero


@export("qh_appendprint")
def qh_appendprint(qh: UInt64, format: Int32) abi("C"):
    appendprint(qh, format)


@export("qh_checkflags")
def qh_checkflags(qh: UInt64, command: UInt64, hiddenflags: UInt64) abi("C"):
    try:
        checkflags(qh, command, hiddenflags)
    except failure:
        jump_failure(failure)


@export("qh_clear_outputflags")
def qh_clear_outputflags(qh: UInt64) abi("C"):
    clear_outputflags(qh)


@export("qh_clock")
def qh_clock(qh: UInt64) abi("C") -> UInt64:
    try:
        return clock(qh)
    except failure:
        jump_failure(failure)
    return 0


@export("qh_freebuffers")
def qh_freebuffers(qh: UInt64) abi("C"):
    try:
        freebuffers(qh)
    except failure:
        jump_failure(failure)


@export("qh_freebuild")
def qh_freebuild(qh: UInt64, allmem: UInt32) abi("C"):
    try:
        freebuild(qh, allmem)
    except failure:
        jump_failure(failure)


@export("qh_freeqhull")
def qh_freeqhull(qh: UInt64, allmem: UInt32) abi("C"):
    try:
        freeqhull(qh, allmem)
    except failure:
        jump_failure(failure)


@export("qh_init_A")
def qh_init_A(qh: UInt64, infile: UInt64, outfile: UInt64, errfile: UInt64, argc: Int32, argv: UInt64) abi("C"):
    try:
        init_A(qh, infile, outfile, errfile, argc, argv)
    except failure:
        jump_failure(failure)


@export("qh_init_B")
def qh_init_B(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, ismalloc: UInt32) abi("C"):
    try:
        init_B(qh, points, numpoints, dim, ismalloc)
    except failure:
        jump_failure(failure)


@export("qh_init_qhull_command")
def qh_init_qhull_command(qh: UInt64, argc: Int32, argv: UInt64) abi("C"):
    try:
        init_qhull_command(qh, argc, argv)
    except failure:
        jump_failure(failure)


@export("qh_initflags")
def qh_initflags(qh: UInt64, command: UInt64) abi("C"):
    try:
        initflags(qh, command)
    except failure:
        jump_failure(failure)


@export("qh_initqhull_buffers")
def qh_initqhull_buffers(qh: UInt64) abi("C"):
    try:
        initqhull_buffers(qh)
    except failure:
        jump_failure(failure)


@export("qh_initqhull_globals")
def qh_initqhull_globals(qh: UInt64, points: UInt64, numpoints: Int32, dim: Int32, ismalloc: UInt32) abi("C"):
    try:
        initqhull_globals(qh, points, numpoints, dim, ismalloc)
    except failure:
        jump_failure(failure)


@export("qh_initqhull_mem")
def qh_initqhull_mem(qh: UInt64) abi("C"):
    try:
        initqhull_mem(qh)
    except failure:
        jump_failure(failure)


@export("qh_initqhull_outputflags")
def qh_initqhull_outputflags(qh: UInt64) abi("C"):
    try:
        initqhull_outputflags(qh)
    except failure:
        jump_failure(failure)


@export("qh_initqhull_start")
def qh_initqhull_start(qh: UInt64, infile: UInt64, outfile: UInt64, errfile: UInt64) abi("C"):
    try:
        initqhull_start(qh, infile, outfile, errfile)
    except failure:
        jump_failure(failure)


@export("qh_initqhull_start2")
def qh_initqhull_start2(qh: UInt64, infile: UInt64, outfile: UInt64, errfile: UInt64) abi("C"):
    try:
        initqhull_start2(qh, infile, outfile, errfile)
    except failure:
        jump_failure(failure)


@export("qh_initthresholds")
def qh_initthresholds(qh: UInt64, command: UInt64) abi("C"):
    try:
        initthresholds(qh, command)
    except failure:
        jump_failure(failure)


@export("qh_lib_check")
def qh_lib_check(qhullLibraryType: Int32, qhTsize: Int32, vertexTsize: Int32, ridgeTsize: Int32, facetTsize: Int32,
                 setTsize: Int32, qhmemTsize: Int32) abi("C"):
    lib_check(qhullLibraryType, qhTsize, vertexTsize, ridgeTsize, facetTsize, setTsize, qhmemTsize)


@export("qh_option")
def qh_option(qh: UInt64, opt: UInt64, i: UInt64, r: UInt64) abi("C"):
    try:
        option(qh, opt, maybe_at[Int32](i), maybe_at[Float64](r))
    except failure:
        jump_failure(failure)


@export("qh_zero")
def qh_zero(qh: UInt64, errfile: UInt64) abi("C"):
    try:
        zero(qh, errfile)
    except failure:
        jump_failure(failure)
