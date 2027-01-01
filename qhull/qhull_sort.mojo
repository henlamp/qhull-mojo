# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Use the same native libc qsort as the C reference."""
from qhull_errors import QhullFailure
from qhull_set import set_size
from refs import Ref, Set
from std.ffi import external_call
from structs import QhT

comptime SortCompare[T: AnyType] = def(Ref[T], Ref[T]) thin -> Int32


def compare_slots[T: AnyType, //, cmp: SortCompare[T]](a: Ref[Ref[T]], b: Ref[Ref[T]]) -> Int32:
    return cmp(a[], b[])


def sort_array[T: AnyType, //, cmp: SortCompare[T]](base: Ref[Ref[T]], n: Int):
    """qsort(base, n, sizeof(void *), cmp) with reference tie order."""
    if n <= 1:
        return
    var callback: def(Ref[Ref[T]], Ref[Ref[T]]) thin -> Int32 = compare_slots[cmp]
    external_call["qsort", NoneType](base, UInt64(n), UInt64(8), callback)


def sort_set[T: AnyType, //, cmp: SortCompare[T]](qh: Ref[QhT], set: Set[T]) raises QhullFailure:
    """qsort(SETaddr_(set), qh_setsize(set), sizeof(void *), cmp)."""
    sort_array[cmp](set.slots(), Int(set_size(qh, set)))
