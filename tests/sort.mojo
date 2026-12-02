# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
from std.collections import List
from std.ffi import external_call
from raw import load
from qhull_sort import sort_array


def compare_key(a: UInt64, b: UInt64) -> Int32:
    return Int32(a // 10) - Int32(b // 10)


def prefer_right(a: UInt64, b: UInt64) -> Int32:
    return 1


def reference_compare(a: UInt64, b: UInt64) -> Int32:
    return Int32(load[UInt64](a) // 10) - Int32(load[UInt64](b) // 10)


def main() raises:
    var values: List[UInt64] = [23, 11, 21, 12, 22, 10, 33, 32, 31, 13, 20, 30]
    var expected = values.copy()
    comptime Cmp = def(UInt64, UInt64) thin -> Int32
    var callback: Cmp = reference_compare
    external_call["qsort", NoneType](expected.unsafe_ptr(), UInt64(len(expected)), UInt64(8), callback)
    sort_array[compare_key](UInt64(Int(values.unsafe_ptr())), len(values))
    if values != expected:
        raise Error("Native libc tie order differs")
    callback = prefer_right
    external_call["qsort", NoneType](expected.unsafe_ptr(), UInt64(len(expected)), UInt64(8), callback)
    sort_array[prefer_right](UInt64(Int(values.unsafe_ptr())), len(values))
    if values != expected:
        raise Error("Native libc non-total comparator order differs")
    print("PASS: native libc qsort tie and non-total comparator order")
