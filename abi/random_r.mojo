# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull random_r.c: the C symbols, bodies in qhull/qhull_random.mojo."""
from qhull_random import (
    argv_to_command, argv_to_command_size, rand, randomfactor, randommatrix, srand, strtod, strtol,
)
from refs import Ref
from structs import QhT


@export("qh_argv_to_command")
def qh_argv_to_command(argc: Int32, argv: Ref[Ref[UInt8]], command: Ref[UInt8], max_size: Int32) abi("C") -> Int32:
    return argv_to_command(argc, argv, command, max_size)


@export("qh_argv_to_command_size")
def qh_argv_to_command_size(argc: Int32, argv: Ref[Ref[UInt8]]) abi("C") -> Int32:
    return argv_to_command_size(argc, argv)


@export("qh_rand")
def qh_rand(qh: Ref[QhT]) abi("C") -> Int32:
    return rand(qh)


@export("qh_srand")
def qh_srand(qh: Ref[QhT], seed: Int32) abi("C"):
    srand(qh, seed)


@export("qh_randomfactor")
def qh_randomfactor(qh: Ref[QhT], scale: Float64, offset: Float64) abi("C") -> Float64:
    return randomfactor(qh, scale, offset)


@export("qh_randommatrix")
def qh_randommatrix(qh: Ref[QhT], buffer: Ref[Float64], dim: Int32, rows: Ref[Ref[Float64]]) abi("C"):
    randommatrix(qh, buffer, dim, rows)


@export("qh_strtod")
def qh_strtod(s: Ref[UInt8], endp: Ref[Ref[UInt8]]) abi("C") -> Float64:
    return strtod(s, endp[])


@export("qh_strtol")
def qh_strtol(s: Ref[UInt8], endp: Ref[Ref[UInt8]]) abi("C") -> Int32:
    return strtol(s, endp[])
