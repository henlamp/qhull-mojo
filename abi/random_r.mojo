# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull random_r.c: the C symbols, bodies in qhull/qhull_random.mojo."""
from qhull_random import (argv_to_command, argv_to_command_size, rand, randomfactor, randommatrix, srand,
                          strtod, strtol)
from qhull import out_at


@export("qh_argv_to_command")
def qh_argv_to_command(argc: Int32, argv: UInt64, command: UInt64, max_size: Int32) abi("C") -> Int32:
    return argv_to_command(argc, argv, command, max_size)


@export("qh_argv_to_command_size")
def qh_argv_to_command_size(argc: Int32, argv: UInt64) abi("C") -> Int32:
    return argv_to_command_size(argc, argv)


@export("qh_rand")
def qh_rand(qh: UInt64) abi("C") -> Int32:
    return rand(qh)


@export("qh_srand")
def qh_srand(qh: UInt64, seed: Int32) abi("C"):
    srand(qh, seed)


@export("qh_randomfactor")
def qh_randomfactor(qh: UInt64, scale: Float64, offset: Float64) abi("C") -> Float64:
    return randomfactor(qh, scale, offset)


@export("qh_randommatrix")
def qh_randommatrix(qh: UInt64, buffer: UInt64, dim: Int32, rows: UInt64) abi("C"):
    randommatrix(qh, buffer, dim, rows)


@export("qh_strtod")
def qh_strtod(s: UInt64, endp: UInt64) abi("C") -> Float64:
    return strtod(s, out_at[UInt64](endp))


@export("qh_strtol")
def qh_strtol(s: UInt64, endp: UInt64) abi("C") -> Int32:
    return strtol(s, out_at[UInt64](endp))
