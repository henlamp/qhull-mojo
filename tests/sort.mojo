# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
from std.collections import List
from std.ffi import external_call
from qhull_sort import sort_array
from refs import Ref


def compare_key(a: Ref[NoneType], b: Ref[NoneType]) -> Int32:
    return Int32(a.address // 10) - Int32(b.address // 10)


def prefer_right(a: Ref[NoneType], b: Ref[NoneType]) -> Int32:
    return 1


def reference_compare(a: Ref[Ref[NoneType]], b: Ref[Ref[NoneType]]) -> Int32:
    return compare_key(a[], b[])


def reference_right(a: Ref[Ref[NoneType]], b: Ref[Ref[NoneType]]) -> Int32:
    return prefer_right(a[], b[])


def main() raises:
    var values: List[UInt64] = [23, 11, 21, 12, 22, 10, 33, 32, 31, 13, 20, 30]
    var expected = values.copy()
    comptime Cmp = def(Ref[Ref[NoneType]], Ref[Ref[NoneType]]) thin -> Int32
    var callback: Cmp = reference_compare
    external_call["qsort", NoneType](Ref(to=expected[0]).of[Ref[NoneType]](), UInt64(len(expected)), UInt64(8), callback)
    sort_array[compare_key](Ref(to=values[0]).of[Ref[NoneType]](), len(values))
    if values != expected:
        raise Error("Native libc tie order differs")
    callback = reference_right
    external_call["qsort", NoneType](Ref(to=expected[0]).of[Ref[NoneType]](), UInt64(len(expected)), UInt64(8), callback)
    sort_array[prefer_right](Ref(to=values[0]).of[Ref[NoneType]](), len(values))
    if values != expected:
        raise Error("Native libc non-total comparator order differs")
    print("PASS: native libc qsort tie and non-total comparator order")
