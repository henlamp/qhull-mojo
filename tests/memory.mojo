# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
"""Cleanup counters and native error boundaries."""
from std.collections import Array
from std.ffi import external_call
from cstdio import stderr_file
from qhull import QHMEM_CNTLONG, QHMEM_FREELONG, QHMEM_TOTLONG, errexit, out_ptr, set_i32, set_u32, u32
from qhull_errors import NATIVE_CLEANUP_BOUNDARY
from qhull_layout import QH_SIZE, QH_NOerrexit, qh_ERRmem, qh_ERRqhull
from qhull_global import freeqhull_native, zero
from qhull_mem import mem_freeshort, mem_initbuffers

def main() raises:
    var qh = external_call["calloc", UInt64](UInt64(1), UInt64(QH_SIZE))
    if not qh:
        raise Error("qhT allocation failed")
    set_i32(qh, QHMEM_CNTLONG, 5)
    set_i32(qh, QHMEM_FREELONG, 2)
    set_i32(qh, QHMEM_TOTLONG, 99)
    var count = Array[Int32, 1](fill=0)
    var size = Array[Int32, 1](fill=0)
    mem_freeshort(qh, out_ptr(count), out_ptr(size))
    if count[0] != 3 or size[0] != 99:
        raise Error("cleanup counters did not survive the optimized call")
    try:
        zero(qh, stderr_file())
    except failure:
        raise Error("Initialization failed: " + String(failure.code))
    set_u32(qh, QH_NOerrexit, NATIVE_CLEANUP_BOUNDARY)
    var code: Int32 = 0
    try:
        errexit(qh, qh_ERRmem)
    except failure:
        code = failure.code
    if code != qh_ERRmem:
        raise Error("Native cleanup did not return its failure")
    code = 0
    try:
        mem_initbuffers(qh, 0, 3, 1, 1024, 1024)
    except failure:
        code = failure.code
    if code != qh_ERRqhull:
        raise Error("Invalid memory alignment was accepted")
    try:
        freeqhull_native(qh, 0)
    except failure:
        raise Error("Empty cleanup failed: " + String(failure.code))
    if u32(qh, QH_NOerrexit) != 1:
        raise Error("Cleanup boundary was not reset")
    external_call["free", NoneType](qh)
    print("PASS: native cleanup out-pointers")
