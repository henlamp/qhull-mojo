# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Use the same native libc qsort as the C reference."""
from qhull_errors import QhullFailure
from raw import load
from qhull_geom import first_
from qhull_set import set_size
from std.ffi import external_call
from std.memory import Pointer

comptime SortCompare = def(UInt64, UInt64) thin -> Int32


def compare_slots[cmp: SortCompare](a: UInt64, b: UInt64) -> Int32:
    return cmp(load[UInt64](a), load[UInt64](b))


def sort_array[cmp: SortCompare](base: UInt64, n: Int):
    """qsort(base, n, sizeof(void *), cmp) with reference tie order."""
    if n <= 1:
        return
    var callback: SortCompare = compare_slots[cmp]
    external_call["qsort", NoneType](Pointer[UInt64, MutUntrackedOrigin](unsafe_from_address=Int(base)), UInt64(n), UInt64(8), callback)


def sort_set[cmp: SortCompare](qh: UInt64, set: UInt64) raises QhullFailure:
    """qsort(SETaddr_(set), qh_setsize(set), sizeof(void *), cmp)."""
    sort_array[cmp](first_(set), Int(set_size(qh, set)))
