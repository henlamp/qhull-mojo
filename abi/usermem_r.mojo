# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull C allocation and exit entry points."""
from qhull import qh_exit, qh_malloc, qh_free
from refs import Ref

@export("qh_exit")
def exit_process(code: Int32) abi("C"):
    qh_exit(code)

@export("qh_malloc")
def allocate(size: UInt64) abi("C") -> Ref[NoneType]:
    return qh_malloc(size)

@export("qh_free")
def deallocate(address: Ref[NoneType]) abi("C"):
    qh_free(address)
