# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
"""Cleanup counters and native error boundaries."""
from std.ffi import external_call
from std.sys.info import size_of
from cstdio import stderr_file
from qhull import errexit
from qhull_errors import NATIVE_CLEANUP_BOUNDARY
from qhull_layout import qh_ERRmem, qh_ERRqhull
from qhull_global import freeqhull_native, zero
from qhull_mem import mem_freeshort, mem_initbuffers
from refs import Ref
from structs import QhT

def main() raises:
    var qh = external_call["calloc", Ref[QhT]](UInt64(1), UInt64(size_of[QhT]()))
    if not qh:
        raise Error("qhT allocation failed")
    qh[].qhmem.cntlong = 5
    qh[].qhmem.freelong = 2
    qh[].qhmem.totlong = 99
    var count = Int32(0)
    var size = Int32(0)
    mem_freeshort(qh, count, size)
    if count != 3 or size != 99:
        raise Error("cleanup counters did not survive the optimized call")
    try:
        zero(qh, stderr_file())
    except failure:
        raise Error("Initialization failed: " + String(failure.code))
    qh[].NOerrexit = NATIVE_CLEANUP_BOUNDARY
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
        freeqhull_native(qh, False)
    except failure:
        raise Error("Empty cleanup failed: " + String(failure.code))
    if qh[].NOerrexit.value != 1:
        raise Error("Cleanup boundary was not reset")
    external_call["free", NoneType](qh)
    print("PASS: native cleanup out-pointers")
