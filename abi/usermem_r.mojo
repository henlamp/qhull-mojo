# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull C allocation and exit entry points."""
from qhull import qh_exit, qh_malloc, qh_free

@export("qh_exit")
def exit_process(code: Int32) abi("C"):
    qh_exit(code)

@export("qh_malloc")
def allocate(size: UInt64) abi("C") -> UInt64:
    return qh_malloc(size)

@export("qh_free")
def deallocate(address: UInt64) abi("C"):
    qh_free(address)
